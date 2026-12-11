"""64-Maze Blitz solver.

Reads the single batch file in /input and writes one answer per maze to the
matching file in /output.  (If /input is absent, falls back to stdin/stdout
so the public sample check also works.)

Strategy, chosen per maze by wall density:

* Dense mazes (at least half walls: perfect mazes, serpentines, spirals --
  long one-cell-wide corridors) use a bidirectional breadth-first search
  over a flat padded grid stored as a list of ints.  The sign of a cell's
  value says which side claimed it and its magnitude is the distance from
  that side's endpoint, so one list serves as grid, visited set and
  distance table.  The smaller frontier is expanded each level.

* Open mazes (rooms, caves, random walls, braided mazes) use a
  bit-parallel BFS: the whole grid is one Python int used as a bitmask,
  and one BFS layer is a handful of big-int shifts/ORs executed in C.
  The number of layers equals the answer, which is short for open mazes.

* Before the bit-parallel search, a short bidirectional cell probe runs
  (at most ~20 expanded cells, and only while both frontiers stay small).
  It finishes tiny mazes and close S/E pairs without building a mask, and
  it detects a walled-in pocket at either end -- the one shape where a
  one-directional bit search would scan the whole open area before
  concluding "unreachable".  If both frontiers grow past 6 cells early
  (da + db < 160), the maze is open enough that the bit search wins and
  the probe is abandoned; if a frontier stays tiny (a corridor), the
  probe simply continues as the full bidirectional search.
"""

import os

# Bytes translation table mapping maze characters to ASCII '0'/'1' so a
# joined grid can be turned into a bitmask int with int(buf, 2).
_TO_BITS = bytearray(b"0" * 256)
for _ch in b".SE":
    _TO_BITS[_ch] = 49  # '1'
_TO_BITS = bytes(_TO_BITS)

# Reusable distance buffer for the probe search.  Values are only ever
# read for cells the current maze's grid marks as claimed, and those are
# always written first, so the buffer never needs clearing between mazes.
_DIST = [0] * (122 * 121)


def _cell_bidir_list(R, C, rows, sr, sc, er, ec):
    """Bidirectional BFS on a flat list grid; used for dense mazes.

    Layout: width W = C + 1 (one wall separator column, so left/right
    neighbours never wrap to the next row), plus a wall row at the top
    and bottom.  Cell values: 35 '#', 46 '.' (unclaimed), positive =
    claimed by S side with value distance+1 (skipping 46, which means
    '.'), negative = claimed by E side with value -(distance+1).
    """
    W = C + 1
    g = list(bytearray(b"#" * W + b"#".join(rows) + b"#" + b"#" * W))
    s = (sr + 1) * W + sc
    e = (er + 1) * W + ec
    g[s] = 1
    g[e] = -1
    qa = [s]
    qb = [e]
    ha = hb = 0          # queue heads
    ea = eb = 1          # end of current frontier in each queue
    da = db = 0          # frontier depths
    while ha < ea and hb < eb:
        if ea - ha <= eb - hb:
            da += 1
            best = 1 << 30
            ap = qa.append
            mark = da + 1 if da < 45 else da + 2  # never 46 ('.')
            while ha < ea:
                x = qa[ha]
                ha += 1
                nb = x - 1
                v = g[nb]
                if v == 46:
                    g[nb] = mark
                    ap(nb)
                elif v < 0:
                    cand = da - v - 1
                    if cand < best:
                        best = cand
                nb = x + 1
                v = g[nb]
                if v == 46:
                    g[nb] = mark
                    ap(nb)
                elif v < 0:
                    cand = da - v - 1
                    if cand < best:
                        best = cand
                nb = x - W
                v = g[nb]
                if v == 46:
                    g[nb] = mark
                    ap(nb)
                elif v < 0:
                    cand = da - v - 1
                    if cand < best:
                        best = cand
                nb = x + W
                v = g[nb]
                if v == 46:
                    g[nb] = mark
                    ap(nb)
                elif v < 0:
                    cand = da - v - 1
                    if cand < best:
                        best = cand
            if best != 1 << 30:
                return best
            ea = len(qa)
        else:
            db += 1
            best = 1 << 30
            ap = qb.append
            mark = -db - 1
            while hb < eb:
                x = qb[hb]
                hb += 1
                nb = x - 1
                v = g[nb]
                if v == 46:
                    g[nb] = mark
                    ap(nb)
                elif v > 0 and v != 35:
                    cand = db + (v - 1 if v < 46 else v - 2)
                    if cand < best:
                        best = cand
                nb = x + 1
                v = g[nb]
                if v == 46:
                    g[nb] = mark
                    ap(nb)
                elif v > 0 and v != 35:
                    cand = db + (v - 1 if v < 46 else v - 2)
                    if cand < best:
                        best = cand
                nb = x - W
                v = g[nb]
                if v == 46:
                    g[nb] = mark
                    ap(nb)
                elif v > 0 and v != 35:
                    cand = db + (v - 1 if v < 46 else v - 2)
                    if cand < best:
                        best = cand
                nb = x + W
                v = g[nb]
                if v == 46:
                    g[nb] = mark
                    ap(nb)
                elif v > 0 and v != 35:
                    cand = db + (v - 1 if v < 46 else v - 2)
                    if cand < best:
                        best = cand
            if best != 1 << 30:
                return best
            eb = len(qb)
    return -1


def _probe_bidir(R, C, rows, sr, sc, er, ec):
    """Bidirectional BFS on a bytearray grid with a give-up rule.

    Returns the exact answer, or None if both frontiers grew past 6
    cells within the first 160 combined levels after expanding more
    than 20 cells -- the signal to switch to the bit-parallel search.
    Grid marks: 1 = S side, 2 = E side, 35 = wall, 46 = unclaimed.
    Distances live in the shared _DIST buffer.
    """
    W = C + 1
    g = bytearray(b"#" * W + b"#".join(rows) + b"#" + b"#" * W)
    s = (sr + 1) * W + sc
    e = (er + 1) * W + ec
    g[s] = 1
    g[e] = 2
    dist = _DIST
    dist[s] = 0
    dist[e] = 0
    qa = [s]
    qb = [e]
    ha = hb = 0
    ea = eb = 1
    da = db = 0
    spent = 0
    while ha < ea and hb < eb:
        if spent > 20 and ea - ha > 6 and eb - hb > 6 and da + db < 160:
            return None
        if ea - ha <= eb - hb:
            spent += ea - ha
            da += 1
            best = 1 << 30
            ap = qa.append
            while ha < ea:
                x = qa[ha]
                ha += 1
                nb = x - 1
                v = g[nb]
                if v == 46:
                    g[nb] = 1
                    dist[nb] = da
                    ap(nb)
                elif v == 2:
                    cand = da + dist[nb]
                    if cand < best:
                        best = cand
                nb = x + 1
                v = g[nb]
                if v == 46:
                    g[nb] = 1
                    dist[nb] = da
                    ap(nb)
                elif v == 2:
                    cand = da + dist[nb]
                    if cand < best:
                        best = cand
                nb = x - W
                v = g[nb]
                if v == 46:
                    g[nb] = 1
                    dist[nb] = da
                    ap(nb)
                elif v == 2:
                    cand = da + dist[nb]
                    if cand < best:
                        best = cand
                nb = x + W
                v = g[nb]
                if v == 46:
                    g[nb] = 1
                    dist[nb] = da
                    ap(nb)
                elif v == 2:
                    cand = da + dist[nb]
                    if cand < best:
                        best = cand
            if best != 1 << 30:
                return best
            ea = len(qa)
        else:
            spent += eb - hb
            db += 1
            best = 1 << 30
            ap = qb.append
            while hb < eb:
                x = qb[hb]
                hb += 1
                nb = x - 1
                v = g[nb]
                if v == 46:
                    g[nb] = 2
                    dist[nb] = db
                    ap(nb)
                elif v == 1:
                    cand = db + dist[nb]
                    if cand < best:
                        best = cand
                nb = x + 1
                v = g[nb]
                if v == 46:
                    g[nb] = 2
                    dist[nb] = db
                    ap(nb)
                elif v == 1:
                    cand = db + dist[nb]
                    if cand < best:
                        best = cand
                nb = x - W
                v = g[nb]
                if v == 46:
                    g[nb] = 2
                    dist[nb] = db
                    ap(nb)
                elif v == 1:
                    cand = db + dist[nb]
                    if cand < best:
                        best = cand
                nb = x + W
                v = g[nb]
                if v == 46:
                    g[nb] = 2
                    dist[nb] = db
                    ap(nb)
                elif v == 1:
                    cand = db + dist[nb]
                    if cand < best:
                        best = cand
            if best != 1 << 30:
                return best
            eb = len(qb)
    return -1


def _bit_bfs(R, C, rows, sr, sc, er, ec):
    """Bit-parallel BFS: the grid is one int bitmask, one layer per step.

    Rows are joined with a '#' separator column (width W = C + 1) so
    horizontal shifts cannot wrap between rows; separator and wall bits
    are 0 in the remaining-cells mask, so frontiers never enter them.
    """
    W = C + 1
    buf = b"#".join(rows).translate(_TO_BITS)
    rem = int(buf, 2)          # open cells not yet visited
    n = len(buf)
    f = 1 << (n - 1 - (sr * W + sc))       # frontier: just S
    eb = 1 << (n - 1 - (er * W + ec))      # target bit: E
    rem ^= f
    d = 0
    d0 = abs(sr - er) + abs(sc - ec)       # Manhattan lower bound
    while f:
        d += 1
        f = ((f << 1) | (f >> 1) | (f << W) | (f >> W)) & rem
        if d >= d0 and f & eb:
            return d
        rem ^= f
    return -1


def solve_one(R, C, rows):
    joined = b"".join(rows)
    sr, sc = divmod(joined.find(83), C)    # 'S'
    er, ec = divmod(joined.find(69), C)    # 'E'
    if joined.count(35) * 2 >= R * C:      # at least half walls
        return _cell_bidir_list(R, C, rows, sr, sc, er, ec)
    ans = _probe_bidir(R, C, rows, sr, sc, er, ec)
    if ans is not None:
        return ans
    return _bit_bfs(R, C, rows, sr, sc, er, ec)


def solve_batch(data):
    toks = data.split()
    t = int(toks[0])
    i = 1
    out = []
    for _ in range(t):
        R = int(toks[i])
        C = int(toks[i + 1])
        i += 2
        out.append(str(solve_one(R, C, toks[i:i + R])))
        i += R
    return ("\n".join(out) + "\n").encode()


def main():
    # In the grading sandbox the case is mounted at /input and answers go
    # to /output; the local process driver passes stand-in directories
    # through these environment variables instead.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(in_dir + "/" + name, "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs(out_dir, exist_ok=True)
        with open(out_dir + "/" + out_name, "wb") as fh:
            fh.write(result)
    else:
        chunks = []
        while True:
            chunk = os.read(0, 1 << 16)
            if not chunk:
                break
            chunks.append(chunk)
        os.write(1, solve_batch(b"".join(chunks)))


if __name__ == "__main__":
    main()

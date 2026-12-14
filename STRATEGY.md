# Strategy — 64-Maze Blitz

## Problem shape

Each test is a batch of up to 64 mazes, at most 250,000 cells in total,
0.75 s wall cap per test including Python startup. Among entries passing
all 12 hidden tests, least total CPU time wins. The hidden tests mix very
different shapes: open grids, rooms with doors, caves, random walls near
the percolation point, serpentine/spiral corridors with answers in the
thousands, perfect and braided mazes, and a test where most mazes have S
or E shut inside a small walled pocket.

No single search is fastest on all of those, so the solver picks per maze.

## Three searches, chosen by wall density and frontier behaviour

Parsing is bytes-level throughout: `data.split()` tokenises the whole
batch in C, each maze's rows stay as `bytes`, and S/E/wall-count come from
`find`/`count` scans of the joined rows.

1. **Dense mazes (≥ half walls)** — perfect mazes, serpentines, spirals:
   bidirectional BFS over a flat padded grid stored as a list of ints.
   Width is `C + 1` (one separator column, so neighbours never wrap
   rows) plus wall rows top and bottom, so all four neighbours are
   `x-1, x+1, x-W, x+W` with no edge checks. The sign of a cell's value
   says which side claimed it, the magnitude is its distance from that
   endpoint — one list is grid, visited set and distance table at once.
   The smaller frontier is expanded each level (queue + head index +
   level-end marker, no per-level list allocation). A corridor maze's
   answer can be ~4,000 steps; cell BFS visits each open cell once,
   which beats any per-step whole-grid operation there.

2. **Open mazes (< half walls)** — rooms, caves, random walls, braided
   mazes: bit-parallel BFS. The grid becomes one Python int bitmask
   (rows joined with a `#` separator, translated to `0`/`1` bytes,
   `int(buf, 2)`), and one BFS layer is
   `((f<<1)|(f>>1)|(f<<W)|(f>>W)) & rem` — a few big-int operations in
   C. Layer count equals the answer, which is short (≤ ~400) for open
   shapes, so this is several times faster than visiting every cell in
   Python. The target check is skipped until the Manhattan lower bound
   is reached.

3. **Probe before the bit search**: a short bidirectional cell BFS
   (bytearray grid + a reusable distance buffer that is never cleared,
   since values are only read for cells the current grid marks claimed).
   It finishes tiny mazes and close S/E pairs without building a mask,
   and it detects a walled pocket at either end — the shape where a
   one-directional bit search would scan the whole open area before
   answering -1. Give-up rule: once more than 20 cells are expanded and
   both frontiers exceed 6 cells within the first 160 combined levels,
   the maze is open enough that the bit search wins, so the probe is
   abandoned. If one frontier stays tiny (a corridor inside an
   otherwise open maze), the probe simply continues as the full search;
   the `da + db < 160` condition also stops a late switch to the bit
   search when the answer is already known to be long.

## Corridor chain-walking

Both cell searches share one observation: a single-cell frontier in a
corridor maze expands to exactly one new cell per level for hundreds or
thousands of levels, and the per-level queue bookkeeping then costs as
much as the search itself. So whenever a frontier is a single cell, that
side is walked directly: while the current cell has exactly one
unclaimed neighbour and no opposing neighbour, claim it and move on,
checking only the forward and side neighbours (the predecessor is
behind). The walk stops at a junction (≥2 unclaimed neighbours, expanded
as a normal level), a dead end (unreachable), or opposing territory
(answer).

Correctness is the ordinary bidirectional invariant, just unbalanced:
each side still expands level by level, so its claimed set is exactly
the cells within its current distance. If a path shorter than the first
meeting candidate existed, some cell on it would already be claimed by
both sides, and the second claim would have detected the meeting
earlier. Serpentine and spiral mazes are single corridors, so one walk
from S reaches E outright and the other side never expands.

In the probe search, a straight horizontal run whose side cells are all
walls is skipped in bulk: a few C-level `bytearray.find`/`rfind` scans
bound the run (forward cells `.`, side rows `#`), the run is claimed
with one slice assignment, and its distances are backfilled from a
recorded segment only if the walk ends at a junction — a walk that
reaches the other side or a dead end never needs them.

Measured on the simulated 12-test suite below, interleaved min-of-9:
v1 99–101 ms total in-process, v2 with chain-walking 59–60 ms
(−41%); the serpentine test drops from ~39–42 ms to ~8 ms. Probe
give-up parameters (frontier > 6, spent > 20, da + db < 160) and the
50% density gate were re-swept and kept: earlier give-up bought ~1–3%
on the suite at the price of abandoning pocket detection sooner, which
is the asymmetric risk on the hidden pocket test.

## Why these thresholds

Measured locally (Python 3.12, shared VM; grader is slower but the
ordering is what matters) on generated batches of ~250,000 cells per
shape, comparing unidirectional cell BFS, bidirectional cell BFS,
bit-parallel BFS and hybrids:

- Open 120×120: bit-parallel ~0.85 ms/maze vs ~6 ms cell BFS.
- Serpentine (answer ~7,000): cell bidirectional ~5.6 ms/maze vs
  ~15 ms bit-parallel (one layer per step of a 14k-bit int).
- Perfect maze: cell wins; braided at ≥ ~5% wall removal, bit wins —
  that crossover sits near 50% wall density, hence the density gate.
- Pocket-unreachable open maze: probe/bidirectional ~0.05 ms vs
  ~0.85 ms bit-parallel scanning the whole grid.
- Probe budget: 0–20 expanded cells was fastest overall on a simulated
  12-test suite; larger budgets only pay off if pockets are room-sized,
  and cost more on every open test than they save on the pocket test.

## Correctness

- Public examples: 3/3 via `grade-local` (100/100 points).
- 900 generated mazes (random walls at several densities, perfect,
  braided, serpentine, rooms, caves, pockets; sizes 2×2 up to 40×40 in
  the random sweep, larger in the suite) checked against a slow
  reference BFS: all match. A further 604-maze stress sweep (spirals
  and serpentines in both orientations up to 119×119, perfect/braided,
  rooms, caves, pockets up to 25×25, long straight corridors opening
  into rooms) also matches the reference everywhere.
- A simulated 12-test suite mirroring the described hidden shapes
  (each ≤ ~250,000 cells) runs in ~60 ms total in-process locally
  (v1: ~100 ms on the same machine); the heaviest single test is now
  perfect/braided at ~16 ms in-process, ~43 ms as a subprocess
  including interpreter startup — far under the 0.75 s per-test cap
  even allowing for a several-times-slower grader.

## I/O

Reads the single file in `/input`, writes `/output/<id>.out`. The local
process driver passes stand-in directories via `MAKEFUN_INPUT_DIR` /
`MAKEFUN_OUTPUT_DIR`, which are honoured when set. With no input
directory present it falls back to stdin/stdout, so the listing's sample
check also passes.

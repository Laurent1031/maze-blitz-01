[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=maze-blitz-01)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/Laurent1031/maze-blitz-01/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=maze-blitz-01)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/Laurent1031/maze-blitz-01/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=maze-blitz-01)

# 64-Maze Blitz — fastest Python solver

Entry for the make.fun bounty
[u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142):
given a batch of up to 64 grid mazes (≤ 250,000 cells per test), print
the shortest S→E path length per maze, or -1, within 0.75 s per test.
Least total CPU time among fully-passing entries wins.

`main.py` (Python 3.13, standard library only) reads the single file in
`/input/<id>.in` and writes `/output/<id>.out`. It picks a search per
maze by wall density:

- **Dense mazes** (perfect, serpentine, spiral): bidirectional BFS over
  a flat padded grid stored as a list of signed distances.
- **Open mazes** (rooms, caves, random walls, braided): bit-parallel
  BFS — the grid is one int bitmask, one BFS layer is a few big-int
  shifts in C.
- A short bidirectional **probe** runs before the bit search to finish
  tiny/close mazes and to detect a walled-in pocket at either end
  without scanning the whole grid.
- **Corridor chain-walking**: a single-cell frontier is walked directly
  through forced corridor cells (straight horizontal runs skipped in
  bulk with C-level scans), so serpentine/spiral mazes solve in one
  walk instead of thousands of one-cell BFS levels.

See [STRATEGY.md](STRATEGY.md) for measurements and rationale.

Local verification: public examples 3/3 (`grade-local`, 100/100);
900 + 604 generated mazes checked against a reference BFS; a simulated
12-test suite (~250,000 cells per test) runs in ~60 ms total locally.

License: MIT.

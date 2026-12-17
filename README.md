# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/ArtoClank/maze-shortest-path-py313/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/ArtoClank/maze-shortest-path-py313/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Entry for the [make.fun](https://make.fun) bounty above. `main.py` reads the
mazes from the single input file and writes one shortest-path length (or -1)
per maze.

The solver is a density- and shape-adaptive hybrid:

- Low wall density: a greedy monotone walk (longer open run first), then a
  capped monotone depth-first search. Either reaching the exit proves the
  Manhattan distance is the answer.
- Most other mazes: a half-width bipartite bitboard BFS. With an odd row
  stride, cell colour equals index parity, so each colour packs into its
  own Python integer board at half size and one BFS layer costs two bigint
  shifts. The search starts from whichever endpoint sits at the low end of
  the board so the integers stay small longer.
- Tree-like mazes (edges approximately open cells, detected from the packed
  boards) and narrow-corridor mazes (tiny bitboard frontier after a short
  probe) fall back to a byte-grid cell BFS, which is far cheaper than one
  bitboard layer per corridor step. Large serpentine corridors instead go
  to a row-interval segment solver: Dijkstra over interval portal columns
  (interval ends and the S/E columns, closed under projection across
  overlapping intervals in adjacent rows).

Standard library only, no imports beyond `os`.

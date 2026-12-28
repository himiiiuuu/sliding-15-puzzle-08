# Sliding 15-Puzzle Blitz — Fastest Solver

Entry for the [make.fun](https://make.fun) bounty
[Sliding 15-Puzzle Blitz: Fastest Solver](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012).

![bounty](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)
![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/himiiiuuu/sliding-15-puzzle-08/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/himiiiuuu/sliding-15-puzzle-08/reward.svg)

## Approach

The program reads one `.in` file holding several 4x4 boards and
writes the proven minimum number of slides for each board, one
answer per line, to the matching `.out` file. It runs as
`python3 -P -s main.py` with the Python standard library only.

Search is exact A*. The heuristic is the maximum over four additive
pattern-database partitions; each partition splits the fifteen tiles
into three disjoint groups of five, and each group table stores, for
every placement of its tiles, how far the cheapest abstract solution
(minimised over the blank position) exceeds the group's Manhattan
distance. Tables are precomputed offline, compressed per group, and
kept base64-encoded in `tables.txt`.

Easy files never pay the table load: when every board starts within
Manhattan distance 24, a Manhattan-only A* tries first under a shared
expansion budget, and only boards it cannot finish fall back to the
pattern-database search, which loads the tables lazily once.

## License

MIT, see `LICENSE`.

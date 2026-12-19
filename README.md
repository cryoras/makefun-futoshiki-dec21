# Futoshiki Blitz: Fastest Inequality Grid Solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/cryoras/makefun-futoshiki-dec21/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/cryoras/makefun-futoshiki-dec21/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Reads the single case file in `/input` (or `MAKEFUN_INPUT_DIR`), solves
each Futoshiki puzzle in the batch (up to 32 grids, 4x4 to 8x8), and
writes the solved grids to the matching file in `/output` (or
`MAKEFUN_OUTPUT_DIR`), in input order.

The solver keeps each cell's possible values as a bitmask and propagates
with a work queue: a settled value leaves its row and column, every
inequality trims the smaller cell below the larger cell's maximum and
the larger cell above the smaller cell's minimum (seeded with
longest-chain bounds from the inequality graph), and changed rows and
columns are scanned for hidden singles and naked subsets. Search then
branches on the cell with the fewest values left, trying the
least-constraining value first.

Local benchmark (Python 3.12, min of 30 in-process runs): the practice
file of 31 puzzles in 10.2 ms; synthetic clue-minimized batches of
20 many-inequality 8x8 puzzles in 24.8 ms, 8 hard 8x8 puzzles in
2.9 ms, and 30 mixed-size puzzles in 7.3 ms.

## Run

```sh
python3 -P -s main.py
```

Python 3.13, standard library only, no network.

Built for make.fun.

# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/WuYuanJie-211/setcover-blitz-20261228/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/WuYuanJie-211/setcover-blitz-20261228/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover for batches of instances (universe up to 40
elements, up to 64 subsets), in pure-stdlib Python 3.13. `main.py` reads
the sole `/input/<id>.in` file (or `$MAKEFUN_INPUT_DIR`) and writes
`/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`), one answer per instance:
the fewest subsets covering the universe, or `-1` when impossible.

## Method

- Drop empty/duplicate subsets and any subset dominated by another;
  renumber elements rarest-first so the lowest set bit of a remaining
  mask is the most constrained uncovered element.
- Lower bounds: capacity (largest subset sizes), a greedy packing of
  elements no two sharing a subset, and fractional packing weights
  (formula start, scaled feasible, one coordinate-ascent pass).
- Iterative deepening from the lower bound to the greedy upper bound:
  depth-first search branching on the most constrained element,
  candidate residuals largest-first with dominated ones dropped,
  capacity/weight/packing pruning at every node, and a memo of failed
  remaining masks with the strongest failed budget.

## Local verification

All four public examples match their reference outputs exactly. The
solver also agrees with brute force on 2,560 random small instances
(universe up to 16), and stays well inside the 1.7 s cap on unfiltered
64-instance stress batches at the maximum size (40 elements, 64
subsets) across fixed-size, chance, neighborhood, hidden-cover and
fixed-count generators.

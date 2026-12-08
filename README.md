# 0/1 Knapsack Blitz — Fastest Exact Solver

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/belahteko/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/belahteko/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the make.fun bounty
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).

`main.py` is a Python 3 standard-library-only exact 0/1 knapsack solver.
It reads a batch of instances from stdin (first line `T`; per case `N W`
followed by `N` lines of `weight value`) and writes one line per case with
the maximum total value that fits within capacity `W`.

## Method

The solver picks its engine adaptively per case:

- **Branch-and-bound** over items sorted by value density, with a
  fractional (LP) upper bound evaluated in O(log N) from prefix sums, a
  greedy lower bound, and LP reduced-cost fixing that shrinks the search
  to the core items.
- **Packed-field (SWAR) dynamic programming** as fallback: the whole DP
  table lives in one big integer, one fixed-width field per capacity (or
  per value, whichever table is smaller), and each item is applied with a
  constant number of big-int operations executed in C.
- A sparse Pareto-frontier DP and unbounded branch-and-bound guarantee an
  exact answer on every instance.

Verified against brute force on 1,500 random small cases across six
regimes (uniform, correlated, subset-sum, tiny values, values up to
10^12, zeros), plus cross-checks between all engines on medium cases.

## License

MIT — see `LICENSE`.

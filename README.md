[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/imnotripper/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/imnotripper/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

# knapsack-blitz-solver

Exact 0/1 knapsack solver for the [make.fun bounty](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) — fastest exact solver wins.

`main.py` (Python 3.13, standard library only, no network) reads the batch
of cases from `/input/<id>.in` and writes one exact optimal integer per
case to `/output/<id>.out`. Input format: first line `T`, then per case a
line `N W` followed by `N` lines of `weight value`.

## Method

A hybrid exact solver that dispatches per case on the bound the case
meets:

- **All-fit shortcut** — if every usable item fits, the answer is the sum
  of the values.
- **Packed SWAR DP** — the DP array lives in one Python `int`, one field
  per capacity (or per value). Each item update is a shift, an add, and a
  field-wise parallel max done with a guard bit per field, so the whole
  update runs in C big-integer arithmetic. Used when `n·W ≤ 2,000,000`
  (weight DP) or `n·V ≤ 2,000,000` (value DP, with the weight bits flipped
  so maximizing the key minimizes the weight).
- **Pareto-frontier DP** (capped) and **meet-in-the-middle** with packed
  subset sums and a two-pointer merge for `n ≤ 30` with huge `W` and `V`.
- **Safe multiplicity reductions** — per weight class keep only the top
  `⌊W/w⌋` values; per value class only the lightest `⌊W/w_min⌋` weights
  (pure exchange argument, optimum preserved).

No heuristics, no approximations: every path is exact. See
[DESIGN.md](DESIGN.md) for the full design, the (deliberately avoided)
dominance-prune trap, and the benchmark numbers.

## Correctness

- All 4 public examples pass byte-for-byte.
- 4,314 brute-force cross-checks plus 300 MITM cross-checks against an
  independently written reference and 120 reduction-path checks — zero
  mismatches.

## Run locally

```sh
mkdir -p /input /output
cp <test>.in /input/
python3 main.py        # writes /output/<test>.out
```

## License

MIT — see [LICENSE](LICENSE).

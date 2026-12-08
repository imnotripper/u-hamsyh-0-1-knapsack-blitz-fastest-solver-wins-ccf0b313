# DESIGN.md — knapsack-blitz-solver

Exact 0/1 knapsack solver for the make.fun competition
`u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313`.
Python 3.13, standard library only, no network. `main.py` reads the batch
from `/input/<id>.in` and writes one optimal value per case to
`/output/<id>.out`. The harness hands the directories over in the
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` environment variables when it
does not mount them at `/input` / `/output` (the local process driver);
`main.py` reads the variables with the container paths as fallback, the
same convention the house reference program uses.

## Why this design

The score is CPU time over the ten hidden tests, net of a do-nothing
control, so the whole program is built around one idea: **never do in
Python what a C big-integer operation can do**. Every DP transition is a
handful of big-int ops on a packed array; the per-case Python work is only
parsing, dispatch, and a few small scans.

## Per-case pipeline

1. **Parse once.** The whole file is read as bytes, split, and converted
   with `map(int, ...)`. Cases are sliced out of the flat int list with
   strided slices (C speed), never re-parsed.
2. **Drop the useless.** Items with weight > W can never be taken; items
   with value 0 never change the answer.
3. **All-fit shortcut.** If the usable items' total weight is at most W,
   the answer is the sum of their values. (This is the whole of hidden
   test f03 and the all-fit cases of f05.)
4. **Safe multiplicity reductions** (only when n > 64, where they pay).
   Per weight class, keep only the top `floor(W/w)` values; per value
   class, only the lightest `floor(W/w_min)` weights. A feasible solution
   uses at most that many items of one class, and among them it uses the
   best ones — a pure exchange argument, so the optimum is preserved.
   > Deliberately **not** used: the textbook "dominance" prune (drop an
   > item that another beats in both weight and value). It is **wrong**
   > for 0/1 knapsack: with A=(1,10), B=(2,10), W=3 the optimum {A,B}=20
   > needs the "dominated" B. Dropping it returns 10.
5. **Dispatch** on the bound the case meets (see below).

## Dispatch (exact on every path)

| case shape | method |
|---|---|
| n·W ≤ 2,000,000, packed size sane | weight DP, packed SWAR |
| n·V ≤ 2,000,000, packed size sane | value DP, packed SWAR |
| n ≤ 30 | Pareto-frontier DP (cap 1024), else meet-in-the-middle |
| otherwise (cannot occur per the rules) | plain list DP, then uncapped frontier |

For n ≤ 30 the SWAR branches are taken only when the packed array is
small (≤ 200,000 bits); otherwise the frontier/MITM path is cheaper.

## Packed SWAR DP

The DP array lives in one Python `int`, one field per capacity (weight DP)
or per value (value DP). A field holds a **validity bit** (the most
significant data bit) plus the best value (weight DP) or the least weight
(value DP). One item update is:

```
new = ((dp << shift) & MASK) + item * ONES   # shift + add to every field
dp  = fieldwise_max(dp, new)                 # 8 big-int ops
```

The field-wise max uses a guard bit per field: `d = (a|H) - (b&~H)` is a
borrow-free per-field difference (`a-b+2^S`, guard set iff `a >= b`);
expanding the guard bits to a full-field mask `m` gives
`max = b + (d & m)`. No Python loop touches the array.

For the value DP the order is inverted (least weight wins), so the weight
bits are flipped before the max and flipped back after: maximizing the
flipped key is exactly minimizing the weight, and the validity bit still
dominates invalid fields. A plain numeric min would wrongly prefer
invalid junk fields, which are numerically smaller.

Answer extraction: weight DP takes the max over all fields — by a
doubling fold-max (log₂ rounds of the same parallel max) when there are
many fields, by a short scan otherwise. Value DP clears the validity bit
of fields whose weight exceeds W (one more parallel compare) and reads
the highest surviving field index from its bit length.

## Meet in the middle (n ≤ 30, huge W and V)

Subset sums are packed as single ints (`weight << 40 | value`; value sums
stay below 2^40 for n ≤ 30). Each half is sorted and pruned to its Pareto
frontier (values strictly increasing with weight). The two frontiers are
then merged with a two-pointer walk: the outer (smaller) frontier ascends
in weight, the pointer into the other frontier only moves down as the
remaining capacity shrinks. The near-proportional hidden case (values ≈
weight/1000) makes the full frontier explode to ~23,500 pairs, which is
why the frontier DP is capped at 1024 and falls back to MITM.

## Complexity / memory

- Weight/value SWAR: O(n) big-int ops on `(W+1)·(bits(V)+2)` resp.
  `(V+1)·(bits(W_tot)+2)` bits; capped at 8,000,000 bits per array.
- Frontier DP: O(n · frontier) Python steps, capped at 1024 pairs.
- MITM: O(2^(n/2) log 2^(n/2)) for sorting, then a linear merge.
- Peak memory is a few packed ints (≤ ~1 MB each); the 1024 MB limit is
  never approached. No recursion, no threads, no I/O besides the two
  files.

## Running it

```sh
mkdir -p /input /output
cp <test>.in /input/
python3 main.py        # writes /output/<test>.out
```

Developed and tested on CPython 3.12; the target is 3.13. The code uses
no version-specific features (plain `int` bit operations, `os.listdir`,
list comprehensions), so it runs identically on both. No third-party
packages, no network, no threads, no recursion.

## Correctness evidence

- All 4 public examples pass byte-for-byte.
- 4,314 brute-force cross-checks (n ≤ 14, five input shapes, plus
  targeted edge cases: N=0, W=0, all too heavy, exact fit, zero values,
  equal items, greedy traps, the dominance-trap case above, W=10^18,
  weights 10^12) — 0 mismatches.
- 300 near-proportional / random MITM cases (n 20–30) vs an
  independently written dict-DP reference — 0 mismatches.
- 120 reduction-path cases (n 65–300, duplicate weights/values) vs the
  same reference — 0 mismatches.

## Benchmarks (this VM, CPU time, sum of per-suite minima)

Synthetic suites mirroring the ten hidden tests (same shapes, caps, and
sizes as `competition.yaml`):

| suite | shape | CPU |
|---|---|---|
| f01 | 16 edge cases | ~38 ms |
| f02 | 1500 small random (N 1–12, W 0–60) | ~64 ms |
| f03 | 3 × 15,000 all-fit (incl. W=10^18) | ~87 ms |
| f04 | N=20,000, W=4,000, 250 usable | ~72 ms |
| f05 | 40 mixed cases | ~50 ms |
| f06 | 3 MITM (N 26/28/30, incl. near-proportional) | ~68 ms |
| f07 | N=150, W=8,000, value ≈ weight+800 | ~52 ms |
| f08 | N=20,000, W=60 | ~64 ms |
| f09 | 20 cases, N 80–120, W 500–800 | ~65 ms |
| f10 | 2 × N=500, values 1–4 | ~74 ms |

Total ≈ 634 ms on this VM, of which ~319 ms is the bare Python startup
(null-entry control, 10 runs × ~32 ms) that the official score nets out —
so ≈ 315 ms of solver CPU on a heavily loaded 1.5-CPU VM. The graders
run 4–5× slower than a fast laptop; this VM is currently slower than
that, so these numbers are pessimistic. The winner bar is the best public
score of 74,200 µs (Packed SWAR DP + Meet-in-the-Middle); the next
entries sit at 147,500 / 149,300.

"""Exact 0/1 knapsack solver for the make.fun "0/1 Knapsack Blitz" bounty.

Python 3.13, standard library only, no network. Reads the batch from
/input/<id>.in (the only file in /input) and writes one answer per case to
/output/<id>.out. Standard input is closed and standard output is not read.

Method (per case, exact on every path -- no heuristics, no approximations):
  * drop items that can never be used (weight > W, value 0);
  * if every usable item fits, the answer is the sum of their values;
  * safe multiplicity reductions: per weight class keep only the top
    floor(W/w) values, per value class only the lightest floor(W/w_min)
    weights (an optimal solution can use at most that many of a class,
    and among them it uses the best ones -- a pure exchange argument);
  * dispatch on the case's published bound:
      - weight DP by packed SWAR big-int arithmetic when n*W <= 2,000,000;
      - value DP by packed SWAR big-int arithmetic when n*V <= 2,000,000;
      - Pareto-frontier DP (capped) then packed meet-in-the-middle for
        n <= 30;
      - plain list-comprehension DP as a last-resort fallback.

SWAR packing: the DP array lives in one Python int, one field per capacity
(or per value). Each field holds a validity bit plus the best value (or the
least weight). One item update is a shift, an add of the item's value to
every field, and a parallel field-wise max (resp. min) done with a guard
bit per field, so the whole update runs in C big-int arithmetic.
"""

import os

MAX_NW = 2_000_000          # published bound: n * W / n * V
SWAR_BITS_CAP = 8_000_000   # largest packed DP we will build (bits)
SMALL_SWAR_BITS = 200_000   # below this, SWAR wins even for small n
FRONTIER_CAP = 1024         # abort the frontier DP above this size -> MITM
_M40 = (1 << 40) - 1        # low 40 bits (packed subset values)


# --------------------------------------------------------------------------
# packed (SWAR) dynamic programming
# --------------------------------------------------------------------------

def _pmax(dp, new, h, s):
    """Field-wise max of two packed arrays (guard bit per field at bit s).
    d holds the borrow-free per-field difference dp-new+2**s, so the
    result is new + (d masked to the fields where dp >= new)."""
    d = (dp | h) - (new & ~h)
    g = d & h
    m = g - (g >> s)
    return new + (d & m)


def _pack_params(nfields, maxval):
    """Field width / masks for a packed array of nfields fields holding
    values 0..maxval plus one validity bit and one guard bit per field."""
    b = maxval.bit_length()
    f = b + 2
    s = b + 1
    mask = (1 << (f * nfields)) - 1
    ones = mask // ((1 << f) - 1)   # 1 in the low bit of every field
    return b, f, s, mask, ones


def _field_max(dp, nfields, h, s, f, mask):
    """Max over all fields, by doubling: field 0 ends up holding the
    maximum field value. log2(nfields) parallel-max rounds."""
    k = 1
    while k < nfields:
        dp = _pmax(dp, dp >> (k * f), h, s)
        k <<= 1
    return dp


def weight_swar(items, W, V):
    """DP over capacities. Field i = best value with total weight exactly i
    (validity bit set), or an impossible marker below the validity bit."""
    b, f, s, mask, ones = _pack_params(W + 1, V)
    h = ones << s
    dp = 1 << b                     # field 0: valid, value 0
    for w, v in items:
        new = ((dp << (w * f)) & mask) + v * ones
        # field-wise max, inlined (8 ops): d holds the borrow-free
        # per-field difference dp-new+2**s
        d = (dp | h) - (new & ~h)
        g = d & h
        m = g - (g >> s)
        dp = new + (d & m)
    if W + 1 > 128:
        dp = _field_max(dp, W + 1, h, s, f, mask)
        fld = dp & ((1 << (b + 1)) - 1)
        return fld - (1 << b) if fld >= (1 << b) else 0
    best = 0
    vmask = (1 << (b + 1)) - 1
    valid = 1 << b
    d = dp
    for _ in range(W + 1):
        fld = d & vmask
        if fld >= valid:
            val = fld - valid
            if val > best:
                best = val
        d >>= f
    return best


def value_swar(items, W, V, Wt):
    """DP over values. Field j = least weight reaching total value exactly j
    (validity bit set). Answer: greatest j whose weight is at most W."""
    b, f, s, mask, ones = _pack_params(V + 1, Wt)
    h = ones << s
    lowmask = ones * ((1 << b) - 1)
    dp = 1 << b                     # field 0: valid, weight 0
    for w, v in items:
        new = ((dp << (v * f)) & mask) + w * ones
        # Min over (valid, weight) is a max over (valid, ~weight): flip the
        # weight bits only (validity bit stays the most significant bit),
        # take the field-wise max, flip back. A plain numeric min would
        # prefer invalid junk fields, which are numerically smaller.
        dk = dp ^ lowmask
        nk = new ^ lowmask
        d = (dk | h) - (nk & ~h)
        g = d & h
        m = g - (g >> s)
        dp = (nk + (d & m)) ^ lowmask
    # clear the validity bit of every field whose weight exceeds W
    dpw = dp & lowmask
    d = ((W * ones) | h) - (dpw & ~h)
    g = d & h
    m = g - (g >> s)
    dp &= ~((ones << b) & ~m)
    vbits = (dp >> b) & ones
    return (vbits.bit_length() - 1) // f


# --------------------------------------------------------------------------
# Pareto-frontier DP and meet in the middle (n <= 30, huge W and V)
# --------------------------------------------------------------------------

def frontier(items, W, cap):
    """List of (weight, value) pairs no other pair beats, built item by
    item. Returns the optimum, or None if the frontier exceeds cap."""
    fr = [(0, 0)]
    for w, v in items:
        new = [(a + w, b + v) for a, b in fr if a + w <= W]
        if not new:
            continue
        merged = fr + new
        # weight ascending, value descending within a weight: scan from the
        # lightest, keep a pair only when its value beats every lighter
        # pair's -- that is exactly the Pareto frontier (weight up, value
        # strictly up). (0, 0) is the lightest point and must survive.
        merged.sort(key=lambda t: (t[0], -t[1]))
        out = []
        maxv = -1
        for a, b in merged:
            if b > maxv:
                out.append((a, b))
                maxv = b
        fr = out
        if len(fr) > cap:
            return None
    return fr[-1][1]


def _half_subsets(part, W):
    """All subset sums of one half as packed ints (weight << 40 | value),
    sorted by weight and pruned to the Pareto frontier (values strictly
    increasing with weight). Value sums stay below 2**40 (n <= 30)."""
    subs = [0]
    for w, v in part:
        p = (w << 40) | v
        subs += [s + p for s in subs if (s >> 40) + w <= W]
    subs.sort()
    pr = []
    maxv = -1
    for s in subs:
        vv = s & _M40
        if vv > maxv:
            pr.append(s)
            maxv = vv
    return pr


def mitm(items, W):
    """Meet in the middle: both halves pruned to their Pareto frontiers,
    then a two-pointer merge. Both lists are sorted by weight with values
    strictly increasing, so for each right subset (ascending weight) the
    best left partner is the heaviest one still fitting, found by a pointer
    that only moves down as the remaining capacity shrinks."""
    n = len(items)
    half = n // 2
    left = _half_subsets(items[:half], W)
    right = _half_subsets(items[half:], W)
    # outer = the smaller frontier; the pointer into the other only moves
    # down as the remaining capacity shrinks (outer weights ascend)
    if len(left) > len(right):
        left, right = right, left
    j = len(right) - 1
    best = 0
    for s in left:
        rem = W - (s >> 40)
        while (right[j] >> 40) > rem:
            j -= 1
        cand = (s & _M40) + (right[j] & _M40)
        if cand > best:
            best = cand
    return best


# --------------------------------------------------------------------------
# plain list DP fallbacks (only when a packed DP would be oversized)
# --------------------------------------------------------------------------

def weight_listdp(items, W):
    dp = [0] * (W + 1)
    for w, v in items:
        dp[w:] = [a if a >= b else b
                  for a, b in zip(dp[w:], (x + v for x in dp[:W + 1 - w]))]
    return dp[W]


def value_listdp(items, W, V):
    inf = 1 << 62
    dp = [inf] * (V + 1)
    dp[0] = 0
    for w, v in items:
        dp[v:] = [a if a <= b else b
                  for a, b in zip(dp[v:], (x + w for x in dp[:V + 1 - v]))]
    ans = 0
    for i, d in enumerate(dp):
        if d <= W:
            ans = i
    return ans


# --------------------------------------------------------------------------
# safe multiplicity reductions
# --------------------------------------------------------------------------

def _reduce_weight_class(pairs, W):
    """Per weight class keep only the top floor(W/w) values: no feasible
    solution uses more of one weight, and among them it uses the best."""
    byw = {}
    for w, v in pairs:
        lst = byw.get(w)
        if lst is None:
            byw[w] = [v]
        else:
            lst.append(v)
    out = []
    for w, vals in byw.items():
        k = W // w
        if len(vals) > k:
            vals.sort(reverse=True)
            vals = vals[:k]
        for v in vals:
            out.append((w, v))
    return out


def _reduce_value_class(items, W):
    """Per value class keep only the lightest floor(W/w_min) weights: no
    feasible solution uses more of one value, and among them the lightest."""
    byv = {}
    for w, v in items:
        lst = byv.get(v)
        if lst is None:
            byv[v] = [w]
        else:
            lst.append(w)
    out = []
    for v, ws in byv.items():
        k = W // min(ws)
        if len(ws) > k:
            ws.sort()
            ws = ws[:k]
        for w in ws:
            out.append((w, v))
    return out


# --------------------------------------------------------------------------
# per-case dispatch
# --------------------------------------------------------------------------

def solve_case(ws, vs, W):
    pairs = [(w, v) for w, v in zip(ws, vs) if w <= W and v > 0]
    if not pairs:
        return 0
    sw, sv = map(sum, zip(*pairs))
    if sw <= W:
        return sv
    items = pairs
    if len(items) > 64:
        items = _reduce_weight_class(items, W)
        items = _reduce_value_class(items, W)
    n = len(items)
    if n == 1:
        return items[0][1]
    V = sum(v for _, v in items)
    Wt = sum(w for w, _ in items)
    if n <= 30:
        if n * W <= MAX_NW and (W + 1) * (V.bit_length() + 2) <= SMALL_SWAR_BITS:
            return weight_swar(items, W, V)
        if n * V <= MAX_NW and (V + 1) * (Wt.bit_length() + 2) <= SMALL_SWAR_BITS:
            return value_swar(items, W, V, Wt)
        r = frontier(items, W, FRONTIER_CAP)
        if r is not None:
            return r
        return mitm(items, W)
    if n * W <= MAX_NW and (W + 1) * (V.bit_length() + 2) <= SWAR_BITS_CAP:
        return weight_swar(items, W, V)
    if n * V <= MAX_NW and (V + 1) * (Wt.bit_length() + 2) <= SWAR_BITS_CAP:
        return value_swar(items, W, V, Wt)
    if n * W <= MAX_NW:
        return weight_listdp(items, W)
    if n * V <= MAX_NW:
        return value_listdp(items, W, V)
    return frontier(items, W, 1 << 22)


# --------------------------------------------------------------------------
# file I/O: /input/<id>.in -> /output/<id>.out
# --------------------------------------------------------------------------

def main():
    # The harness mounts the batch at /input and /output in its container;
    # the local process driver instead hands the directories over in
    # MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR (the house reference program
    # reads them the same way). Fall back to the container paths.
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = os.listdir(indir)
    name = names[0]
    with open(os.path.join(indir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    p = 0
    T = nums[0]
    p = 1
    out = []
    for _ in range(T):
        N = nums[p]
        W = nums[p + 1]
        p += 2
        ws = nums[p:p + 2 * N:2]
        vs = nums[p + 1:p + 2 * N:2]
        p += 2 * N
        out.append(str(solve_case(ws, vs, W)))
    base = name[:-3] if name.endswith(".in") else name
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, base + ".out"), "w") as fh:
        fh.write("\n".join(out))
        fh.write("\n")


if __name__ == "__main__":
    main()

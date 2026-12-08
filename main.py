#!/usr/bin/env python3
"""Exact 0/1 knapsack solver (Python 3 standard library only).

Input (stdin):  first line T; per case a line "N W" followed by N lines
"weight value".  Output: one line per case, the maximum total value that
fits within capacity W.  Every answer is the exact optimum.

Method, chosen adaptively per case:
  1. Branch-and-bound over items sorted by value density, with a fractional
     (LP) upper bound evaluated in O(log N) from prefix sums, a greedy lower
     bound, and LP reduced-cost fixing that shrinks the search to the "core"
     items whose flip penalty does not exceed the LP gap.
  2. If the search exceeds a node budget, fall back to a packed-field
     (SWAR) dynamic program: the whole DP table lives in one big integer,
     one fixed-width field per capacity (or per value, whichever table is
     smaller), and each item is applied with a constant number of big-int
     operations executed in C.
  3. A sparse Pareto-frontier DP and, as a last resort, unbounded
     branch-and-bound guarantee an exact answer on every instance.
"""

import sys
from bisect import bisect_right


# --------------------------------------------------------------------------
# Branch and bound with LP reduced-cost core fixing.
# Returns the optimum, or None if the node budget is exhausted.
# --------------------------------------------------------------------------
def branch_and_bound(wts, vals, cap, node_limit):
    items = sorted(
        ((w, v) for w, v in zip(wts, vals) if w <= cap),
        key=lambda x: x[1] / x[0],
        reverse=True,
    )
    n = len(items)
    if n == 0:
        return 0
    ws = [x[0] for x in items]
    vs = [x[1] for x in items]

    # Prefix sums for O(log N) fractional bounds.
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + ws[i]
        pv[i + 1] = pv[i] + vs[i]
    if pw[n] <= cap:
        return pv[n]

    # Greedy lower bound (density order), plus best single item.
    room = cap
    best = 0
    for w, v in items:
        if w <= room:
            room -= w
            best += v
    top = max(vs)
    if top > best:
        best = top

    # Reduced-cost fixing around the LP break item b.  Any solution that
    # flips item i away from its LP state loses at least penalty_i against
    # the LP bound; if that cannot beat the incumbent, i is fixed and only
    # the remaining core items need searching.  All arithmetic is exact
    # integer arithmetic scaled by the break item's weight.
    b = bisect_right(pw, cap) - 1
    wb = ws[b]
    vb = vs[b]
    # (LP bound - best - 1) * wb ; fix i when penalty_i * wb exceeds this.
    thresh = (pv[b] - best) * wb + (cap - pw[b]) * vb - wb
    core_w = []
    core_v = []
    fixed_w = 0
    fixed_v = 0
    for i in range(n):
        if i < b:
            if vs[i] * wb - vb * ws[i] > thresh:
                fixed_w += ws[i]
                fixed_v += vs[i]
                continue
        elif i > b:
            if vb * ws[i] - vs[i] * wb > thresh:
                continue
        core_w.append(ws[i])
        core_v.append(vs[i])

    # Depth-first search over the core (still density-sorted).  The
    # incumbent is only used for pruning, so the result is combined with
    # it at the end: fixing is valid for beating the incumbent, and the
    # incumbent itself remains a candidate answer.
    m = len(core_w)
    cpw = [0] * (m + 1)
    cpv = [0] * (m + 1)
    for i in range(m):
        cpw[i + 1] = cpw[i] + core_w[i]
        cpv[i + 1] = cpv[i] + core_v[i]
    core_cap = cap - fixed_w
    core_best = best - fixed_v  # value a core solution must beat
    stack = [(0, core_cap, 0)]
    pop = stack.pop
    push = stack.append
    br = bisect_right
    nodes = 0
    while stack:
        idx, room, val = pop()
        nodes += 1
        if nodes > node_limit:
            return None
        if idx == m:
            if val > core_best:
                core_best = val
            continue
        # Fractional bound: take whole items idx..j-1, then a fraction
        # of item j.  Floored, so it is a valid integer upper bound.
        j = br(cpw, cpw[idx] + room, idx, m + 1) - 1
        bound = val + cpv[j] - cpv[idx]
        if j < m:
            rem = room - cpw[j] + cpw[idx]
            if rem > 0:
                bound += rem * core_v[j] // core_w[j]
        if bound <= core_best:
            continue
        push((idx + 1, room, val))  # exclude item idx
        w = core_w[idx]
        if w <= room:
            push((idx + 1, room - w, val + core_v[idx]))  # include it
    result = fixed_v + core_best
    return result if result > best else best


# --------------------------------------------------------------------------
# Packed-field (SWAR) DP by capacity: field c holds the best value using
# capacity c.  Field width B leaves a guard bit so per-field compares and
# adds never carry into a neighbouring field.
# --------------------------------------------------------------------------
def swar_by_capacity(wts, vals, cap, total_v, max_v):
    width = (total_v + max_v).bit_length() + 1
    fields = cap + 1
    ones = ((1 << (fields * width)) - 1) // ((1 << width) - 1)
    bias = ones << (width - 1)
    mask = (1 << (fields * width)) - 1
    dp = 0
    for w, v in zip(wts, vals):
        cand = ((dp + v * ones) << (w * width)) & mask
        # Sign bit of each field of (dp + bias - cand) is set exactly
        # where dp >= cand; expand it to a per-field select mask.
        sign = (dp + bias - cand) & bias
        sel = sign - (sign >> (width - 1))
        dp = (dp & sel) | (cand & ~sel)
    return (dp >> (cap * width)) & ((1 << width) - 1)


# --------------------------------------------------------------------------
# Packed-field DP by value: field t encodes (LIMIT - min weight achieving
# value t), maximised exactly like the capacity table.  Unreachable values
# start at weight cap+1 and only grow, so the encoding stays in range.
# --------------------------------------------------------------------------
def swar_by_value(wts, vals, cap, total_v, total_w, max_w):
    limit = cap + 1 + total_w + max_w
    need = limit.bit_length() + 1
    width = ((need + 7) // 8) * 8  # byte-aligned fields for the final scan
    fields = total_v + 1
    ones = ((1 << (fields * width)) - 1) // ((1 << width) - 1)
    bias = ones << (width - 1)
    mask = (1 << (fields * width)) - 1
    dp = (total_w + max_w) * ones + (cap + 1)  # field 0 = limit, rest lower
    for w, v in zip(wts, vals):
        cand = ((dp - w * ones) << (v * width)) & mask
        sign = (dp + bias - cand) & bias
        sel = sign - (sign >> (width - 1))
        dp = (dp & sel) | (cand & ~sel)
    thresh = 1 + total_w + max_w  # field >= thresh  <=>  weight <= cap
    step = width // 8
    raw = dp.to_bytes(fields * step, "little")
    for t in range(total_v, -1, -1):
        if int.from_bytes(raw[t * step:(t + 1) * step], "little") >= thresh:
            return t
    return 0


# --------------------------------------------------------------------------
# Sparse Pareto-frontier DP.  Returns None if the frontier grows past the
# state budget (the caller then falls back to unbounded branch-and-bound).
# --------------------------------------------------------------------------
def frontier_dp(wts, vals, cap, state_limit=200000):
    ws = [0]
    vs = [0]
    for w, v in zip(wts, vals):
        k = bisect_right(ws, cap - w)
        sw = [x + w for x in ws[:k]]
        sv = [x + v for x in vs[:k]]
        nws = []
        nvs = []
        aw = nws.append
        av = nvs.append
        i = j = 0
        n = len(ws)
        best = -1
        while i < n and j < k:
            if ws[i] < sw[j]:
                cw, cv = ws[i], vs[i]
                i += 1
            elif sw[j] < ws[i]:
                cw, cv = sw[j], sv[j]
                j += 1
            else:
                cw = ws[i]
                cv = vs[i] if vs[i] >= sv[j] else sv[j]
                i += 1
                j += 1
            if cv > best:
                aw(cw)
                av(cv)
                best = cv
        while i < n:
            if vs[i] > best:
                aw(ws[i])
                av(vs[i])
                best = vs[i]
            i += 1
        while j < k:
            if sv[j] > best:
                aw(sw[j])
                av(sv[j])
                best = sv[j]
            j += 1
        if len(nws) > state_limit:
            return None
        ws, vs = nws, nvs
    return vs[-1]


# --------------------------------------------------------------------------
# Per-case dispatch.
# --------------------------------------------------------------------------
def solve_case(wts, vals, cap):
    if cap < 0:
        cap = 0
    base = 0
    # Fast path assumes the usual positive weights/values; anything else
    # goes through an exact normalisation first.
    if wts and (min(wts) <= 0 or min(vals) <= 0):
        nw = []
        nv = []
        for w, v in zip(wts, vals):
            if w > 0:
                if v > 0:
                    nw.append(w)
                    nv.append(v)
            elif w == 0:
                if v > 0:
                    base += v
            elif v > 0:  # negative weight, positive value: always take
                base += v
                cap -= w
            else:  # negative weight/value: model "remove it" as an item
                base += v
                cap -= w
                nw.append(-w)
                nv.append(-v)
        wts, vals = nw, nv

    pairs = [(w, v) for w, v in zip(wts, vals) if w <= cap]
    if not pairs:
        return base
    wts = [p[0] for p in pairs]
    vals = [p[1] for p in pairs]
    total_w = sum(wts)
    total_v = sum(vals)
    if total_w <= cap:
        return base + total_v
    n = len(wts)
    if n == 1:
        return base + vals[0]

    # Packed-DP cost estimates (bit-fields touched, roughly proportional
    # to C-level work).  Use a packed DP directly when it is trivially
    # cheap; otherwise try branch-and-bound first with a node budget
    # sized to how expensive the fallback would be.
    max_v = max(vals)
    max_w = max(wts)
    cap_width = (total_v + max_v).bit_length() + 1
    cap_cost = n * (cap + 1) * cap_width
    val_need = (cap + 1 + total_w + max_w).bit_length() + 1
    val_width = ((val_need + 7) // 8) * 8
    val_cost = n * (total_v + 1) * val_width
    swar_cost = cap_cost if cap_cost <= val_cost else val_cost
    swar_bits = (cap + 1) * cap_width if cap_cost <= val_cost \
        else (total_v + 1) * val_width
    swar_feasible = swar_cost <= 300_000_000 and swar_bits <= 8_000_000

    def run_swar():
        if cap_cost <= val_cost:
            return swar_by_capacity(wts, vals, cap, total_v, max_v)
        return swar_by_value(wts, vals, cap, total_v, total_w, max_w)

    if swar_feasible and swar_cost <= 200_000:
        return base + run_swar()

    if swar_feasible:
        # Budget roughly half the fallback's expected cost in search nodes.
        node_limit = min(30000, max(1500, swar_cost // 2500))
        result = branch_and_bound(wts, vals, cap, node_limit)
        if result is not None:
            return base + result
        return base + run_swar()
    # No packed DP fits: use the frontier only when its state count is
    # provably small, otherwise branch-and-bound is the exact engine.
    frontier_steps = n * min(total_v, cap, 30000)
    if frontier_steps <= 2_000_000:
        result = branch_and_bound(wts, vals, cap, 60000)
        if result is not None:
            return base + result
        result = frontier_dp(wts, vals, cap, state_limit=30000)
        if result is not None:
            return base + result
    return base + branch_and_bound(wts, vals, cap, 1 << 62)


# --------------------------------------------------------------------------
# Parsing.  Official format: T, then per case N W and N weight/value
# pairs.  A single case without the leading T is also accepted when the
# token count only fits that reading.
# --------------------------------------------------------------------------
def parse_cases(nums):
    def attempt(with_t):
        pos = 0
        if with_t:
            if not nums:
                return None
            t = nums[0]
            pos = 1
            if t < 0:
                return None
        else:
            t = 1
        cases = []
        for _ in range(t):
            if pos + 1 >= len(nums):
                return None
            n, cap = nums[pos], nums[pos + 1]
            pos += 2
            if n < 0 or pos + 2 * n > len(nums):
                return None
            seg = nums[pos:pos + 2 * n]
            cases.append((seg[0::2], seg[1::2], cap))
            pos += 2 * n
        if pos != len(nums):
            return None
        return cases

    cases = attempt(True)
    if cases is not None:
        return cases
    cases = attempt(False)
    if cases is not None:
        return cases
    # Best effort on malformed input: read T cases, truncating/padding
    # with whatever tokens are present.
    if not nums:
        return []
    t = nums[0]
    pos = 1
    cases = []
    for _ in range(max(t, 0)):
        if pos + 1 >= len(nums):
            break
        n, cap = nums[pos], nums[pos + 1]
        pos += 2
        n = max(n, 0)
        seg = nums[pos:pos + 2 * n]
        pos += 2 * n
        if len(seg) < 2 * n:
            seg = seg + [0] * (2 * n - len(seg))
        cases.append((seg[0::2], seg[1::2], cap))
    return cases


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    try:
        nums = list(map(int, data))
    except ValueError:
        # Tolerate integral floats such as "10.0".
        nums = [int(float(x)) for x in data]
    out = [str(solve_case(wts, vals, cap))
           for wts, vals, cap in parse_cases(nums)]
    sys.stdout.write("\n".join(out))
    if out:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()

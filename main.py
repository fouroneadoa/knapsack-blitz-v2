"""Exact 0/1 knapsack solver.

Strategy per case: drop unusable items, answer directly when everything
fits, then sort by value/weight ratio and fix every item whose reduced-cost
penalty exceeds the LP gap (exact integer optimum is preserved).  The
remaining core around the break item is solved by whichever exact method
fits its shape: packed-lane (SWAR) DP over capacities for a wide core with
moderate capacity, DP over values for a core with small total value, and
branch-and-bound with a fractional-knapsack bound otherwise.  Small cases
go straight to the packed-lane DP.
"""

from bisect import bisect_right
from os import _exit, environ, listdir

_swar_cache = {}


def swar(cap, items):
    """Max value with weight <= cap, DP over capacities packed into lanes
    of one big integer (lane c holds the best value for capacity c)."""
    total_v = sum(v for w, v in items)
    if total_v == 0 or cap == 0:
        return 0
    lane = total_v.bit_length() + 1
    key = (cap, lane)
    entry = _swar_cache.get(key)
    if entry is None:
        full = (1 << ((cap + 1) * lane)) - 1
        mask = (1 << lane) - 1
        rep = full // mask
        entry = (rep, rep << (lane - 1), full, mask, {})
        _swar_cache[key] = entry
    rep, guard, full, mask, shifts = entry
    dp = 0
    for w, v in items:
        if w > cap:
            continue
        ent = shifts.get(w)
        if ent is None:
            ent = (w * lane, full ^ ((1 << (w * lane)) - 1))
            shifts[w] = ent
        shift, suffix = ent
        cand = ((dp << shift) + v * rep) & suffix
        higher = ((cand | guard) - dp) & guard
        dp ^= (dp ^ cand) & ((higher >> (lane - 1)) * mask)
    return dp >> (cap * lane)


def value_dp(cap, items):
    """Max value with weight <= cap, DP over total value (min weight)."""
    total_v = sum(v for w, v in items)
    inf = 1 << 62
    dp = [inf] * (total_v + 1)
    dp[0] = 0
    for w, v in items:
        if v:
            for x in range(total_v, v - 1, -1):
                nv = dp[x - v] + w
                if nv < dp[x]:
                    dp[x] = nv
    ans = 0
    for x in range(total_v + 1):
        if dp[x] <= cap:
            ans = x
    return ans


def mitm(cap, items):
    """Meet in the middle with a Pareto-pruned second half."""
    half = len(items) // 2

    def subsets(part):
        subs = [(0, 0)]
        for w, v in part:
            subs += [(sw + w, sv + v) for sw, sv in subs if sw + w <= cap]
        return subs

    left = subsets(items[:half])
    right = subsets(items[half:])
    right.sort()
    weights = []
    values = []
    best_v = -1
    for w, v in right:
        if v > best_v:
            weights.append(w)
            values.append(v)
            best_v = v
    ans = 0
    for w, v in left:
        j = bisect_right(weights, cap - w) - 1
        total = v + values[j]
        if total > ans:
            ans = total
    return ans


def solve(cap, items):
    """Exact optimum for one case; items are usable (w <= cap, v > 0)."""
    if not items:
        return 0
    if sum(w for w, v in items) <= cap:
        return sum(v for w, v in items)
    if len(items) <= 14 and cap <= 80:
        return swar(cap, items)
    ordered = sorted(items, key=lambda x: x[1] / x[0], reverse=True)
    # Greedy lower bound in ratio order.
    gw = gv = 0
    for w, v in ordered:
        if gw + w <= cap:
            gw += w
            gv += v
    best = gv
    # Break item: first item that does not fit in the fractional fill.
    cw = 0
    b = len(ordered)
    for i, (w, v) in enumerate(ordered):
        if cw + w > cap:
            b = i
            break
        cw += w
    bw, bv = ordered[b]
    lam = bv / bw
    pvb = 0
    for i in range(b):
        pvb += ordered[i][1]
    gap = pvb + lam * (cap - cw) - best
    thresh = gap + 1e-9 + abs(gap) * 1e-12
    # Reduced-cost fixing: an item whose penalty for deviating from the LP
    # solution exceeds the gap keeps its LP state in some optimum.
    core = []
    base_w = base_v = core_v = 0
    for i, (w, v) in enumerate(ordered):
        if i < b:
            if v - lam * w > thresh:
                base_w += w
                base_v += v
            else:
                core.append((w, v))
                core_v += v
        elif i > b:
            if lam * w - v <= thresh:
                core.append((w, v))
                core_v += v
        else:
            core.append((w, v))
            core_v += v
    if not core:
        return max(best, base_v)
    room_cap = cap - base_w
    cn = len(core)
    if cn > 34 and room_cap <= 12000:
        return max(best, base_v + swar(room_cap, core))
    if core_v <= 400 and cn * core_v <= 30000:
        return max(best, base_v + value_dp(room_cap, core))
    # Branch and bound over the core, fractional bound via prefix sums.
    pw = [0] * (cn + 1)
    pv = [0] * (cn + 1)
    for i, (w, v) in enumerate(core):
        pw[i + 1] = pw[i] + w
        pv[i + 1] = pv[i] + v
    cw = cv = 0
    for w, v in core:
        if cw + w <= room_cap:
            cw += w
            cv += v
    cbest = cv if cv > best - base_v else best - base_v
    stack = [(0, 0, 0)]
    nodes = 0
    while stack:
        i, cw, cv = stack.pop()
        nodes += 1
        if nodes == 60000:
            # Safety valve: switch to a method whose cost is bounded by
            # the case shape instead of exploring an exploding tree.
            if room_cap <= 30000:
                return max(best, base_v + swar(room_cap, core))
            if core_v <= 20000:
                return max(best, base_v + value_dp(room_cap, core))
            if cn <= 38:
                return max(best, base_v + mitm(room_cap, core))
        if cv > cbest:
            cbest = cv
        if i >= cn:
            continue
        room = room_cap - cw
        j = bisect_right(pw, pw[i] + room, i, cn + 1) - 1
        bound_base = cv + pv[j] - pv[i]
        if j < cn:
            w, v = core[j]
            rem = room - (pw[j] - pw[i])
            if bound_base + v * rem / w < cbest + 1 and \
                    bound_base * w + v * rem <= cbest * w:
                continue
        elif bound_base <= cbest:
            continue
        w, v = core[i]
        stack.append((i + 1, cw, cv))
        if cw + w <= room_cap:
            stack.append((i + 1, cw + w, cv + v))
    return max(best, base_v + cbest)


def aggregate(cap, weights, values):
    """Large case with small capacity: per weight keep only the most
    valuable items that could ever fit together."""
    groups = [[] for _ in range(cap + 1)]
    for w, v in zip(weights, values):
        if w <= cap and v:
            groups[w].append(v)
    items = []
    for w in range(1, cap + 1):
        group = groups[w]
        if group:
            group.sort(reverse=True)
            items += [(w, v) for v in group[:cap // w]]
    return items


def run():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    name = listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    answers = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        cap = nums[pos + 1]
        pos += 2
        if n > 1500:
            weights = nums[pos:pos + 2 * n:2]
            values = nums[pos + 1:pos + 2 * n:2]
            pos += 2 * n
            if sum(weights) <= cap:
                answers.append(sum(values))
                continue
            if cap <= 200:
                items = aggregate(cap, weights, values)
            else:
                items = [(w, v) for w, v in zip(weights, values)
                         if w <= cap and v]
        else:
            items = []
            append = items.append
            for _ in range(n):
                w = nums[pos]
                v = nums[pos + 1]
                pos += 2
                if w <= cap and v:
                    append((w, v))
        answers.append(solve(cap, items))
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or environ.get("OUT_DIR") \
        or "/output"
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(out_dir + "/" + out_name, "wb") as fh:
        fh.write(("\n".join(map(str, answers)) + "\n").encode())
    _exit(0)


run()

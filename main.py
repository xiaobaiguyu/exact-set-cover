# Exact minimum set cover: bitmask branch-and-bound (see README).
import os
import sys
sys.setrecursionlimit(10000)


def solve_one(U, masks):
    full = (1 << U) - 1
    # dedupe, drop empty
    masks = list({m & full for m in masks if m & full})
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if full in masks:
        return 1

    forced = 0
    rem = full
    # ---- reduction loop: maximal sets + essential (forced) sets ----
    while True:
        # keep only maximal masks w.r.t. rem
        ms = []
        seen = set()
        for m in masks:
            r = m & rem
            if r and r not in seen:
                seen.add(r)
                ms.append(r)
        ms.sort(key=int.bit_count, reverse=True)
        keep = []
        for m in ms:
            for k in keep:
                if m | k == k:  # m subset of k
                    break
            else:
                keep.append(m)
        masks = keep
        if not rem:
            return forced
        # coverage counts per element in rem
        cnt = [0] * U
        owner = [-1] * U
        for i, m in enumerate(masks):
            x = m
            while x:
                b = x & -x
                e = b.bit_length() - 1
                cnt[e] += 1
                owner[e] = i
                x ^= b
        forced_now = set()
        x = rem
        while x:
            b = x & -x
            e = b.bit_length() - 1
            if cnt[e] == 1:
                forced_now.add(owner[e])
            x ^= b
        if not forced_now:
            break
        for i in forced_now:
            rem &= ~masks[i]
            forced += 1
        if not rem:
            return forced

    # masks are maximal w.r.t. rem; elements outside rem already covered
    M = len(masks)
    sizes = [m.bit_count() for m in masks]
    max_size = max(sizes)

    # element -> bitmask of sets containing it; coverage count
    elem_sets = [0] * U
    for i, m in enumerate(masks):
        bit = 1 << i
        x = m
        while x:
            b = x & -x
            elem_sets[b.bit_length() - 1] |= bit
            x ^= b
    elem_cnt = [s.bit_count() for s in elem_sets]
    # conflict[e] = elements sharing some set with e (for packing bound)
    conflict = [0] * U
    x = rem
    while x:
        b = x & -x
        e = b.bit_length() - 1
        c = 0
        s = elem_sets[e]
        while s:
            sb = s & -s
            c |= masks[sb.bit_length() - 1]
            s ^= sb
        conflict[e] = c & rem
        x ^= b
    # elements ordered by conflict size (packing picks small first)
    pack_order = sorted(
        (e for e in range(U) if (rem >> e) & 1),
        key=lambda e: conflict[e].bit_count(),
    )

    def packing_lb(r):
        avail = r
        c = 0
        for e in pack_order:
            if (avail >> e) & 1:
                c += 1
                avail &= ~conflict[e]
                if not avail:
                    break
        return c

    def greedy(r, weights=None, rng=None):
        chosen = []
        while r:
            best_i = -1
            best_key = -1.0
            cand = []
            for i, m in enumerate(masks):
                g = (m & r).bit_count()
                if not g:
                    continue
                if weights is not None:
                    key = 0.0
                    x = m & r
                    while x:
                        b = x & -x
                        key += weights[b.bit_length() - 1]
                        x ^= b
                else:
                    key = float(g)
                if rng is not None:
                    cand.append((key, i))
                elif key > best_key:
                    best_key = key
                    best_i = i
            if rng is not None:
                cand.sort(reverse=True)
                top = cand[:3]
                # deterministic pseudo-random pick among top
                rng[0] = (rng[0] * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                best_i = top[(rng[0] >> 33) % len(top)][1]
            chosen.append(best_i)
            r &= ~masks[best_i]
        return chosen

    def prune_redundant(chosen, r0):
        # drop sets whose elements are covered by the rest
        changed = True
        while changed:
            changed = False
            for idx in range(len(chosen)):
                rest = 0
                for j, i in enumerate(chosen):
                    if j != idx:
                        rest |= masks[i]
                if rest & r0 == r0:
                    del chosen[idx]
                    changed = True
                    break
        return chosen

    # ---- upper bound: plain greedy first ----
    best_sol = prune_redundant(greedy(rem), rem)
    best = len(best_sol)

    # ---- lower bounds at root ----
    rem_pop = rem.bit_count()
    lb = -(-rem_pop // max_size)
    # top-k gains bound
    gs = sorted(sizes, reverse=True)
    acc = 0
    for k, g in enumerate(gs, 1):
        acc += g
        if acc >= rem_pop:
            if k > lb:
                lb = k
            break
    p = packing_lb(rem)
    if p > lb:
        lb = p
    if lb >= best:
        return forced + best

    # ---- dual-ascent lower bound (several element orders) ----
    elems = [e for e in range(U) if (rem >> e) & 1]
    orders = [
        sorted(elems, key=lambda e: elem_cnt[e]),
        sorted(elems, key=lambda e: conflict[e].bit_count()),
        sorted(elems, key=lambda e: -elem_cnt[e]),
    ]

    best_weights = None
    best_wsum = 0.0
    for order in orders:
        w = [0.0] * U
        load = [0.0] * M
        for e in order:
            delta = 1.0
            s = elem_sets[e]
            while s:
                sb = s & -s
                slack = 1.0 - load[sb.bit_length() - 1]
                if slack < delta:
                    delta = slack
                s ^= sb
            if delta > 0.0:
                w[e] = delta
                s = elem_sets[e]
                while s:
                    sb = s & -s
                    load[sb.bit_length() - 1] += delta
                    s ^= sb
        wsum = sum(w[e] for e in elems)
        if wsum > best_wsum:
            best_wsum = wsum
            best_weights = w
    dlb = int(best_wsum + 1e-9)
    if best_wsum - dlb > 1e-9:
        dlb += 1
    if dlb > lb:
        lb = dlb
    if lb >= best:
        return forced + best

    # ---- more upper-bound heuristics while there is a gap ----
    sol = prune_redundant(greedy(rem, weights=best_weights), rem)
    if len(sol) < best:
        best, best_sol = len(sol), sol
    rng = [0x2545F4914F6CDD1D ^ rem]
    for _ in range(4):
        if lb >= best:
            break
        sol = prune_redundant(greedy(rem, rng=rng), rem)
        if len(sol) < best:
            best, best_sol = len(sol), sol
    if lb >= best:
        return forced + best

    # ---- branch and bound: branch on scarcest uncovered element ----
    memo = {}
    elem_order = sorted(elems, key=lambda e: elem_cnt[e])
    # candidate sets per element, precomputed as lists
    elem_cands = []
    for e in range(U):
        lst = []
        s = elem_sets[e]
        while s:
            sb = s & -s
            lst.append(masks[sb.bit_length() - 1])
            s ^= sb
        elem_cands.append(lst)

    def dfs(r, depth):
        nonlocal best
        if not r:
            if depth < best:
                best = depth
            return
        if depth + 1 >= best:
            return
        seen = memo.get(r)
        if seen is not None and seen <= depth:
            return
        memo[r] = depth
        # lower bounds
        pop = r.bit_count()
        if depth + (-(-pop // max_size)) >= best:
            return
        if depth + packing_lb(r) >= best:
            return
        budget = best - 1 - depth
        buckets = [0] * (max_size + 1)
        for m in masks:
            buckets[(m & r).bit_count()] += 1
        need = pop
        b = budget
        g = max_size
        while b and g:
            take = buckets[g] if buckets[g] < b else b
            need -= take * g
            b -= take
            g -= 1
        if need > 0:
            return
        # scarcest element (static counts: first present in sorted order)
        e_best = -1
        for e in elem_order:
            if (r >> e) & 1:
                e_best = e
                break
        # candidates ordered by gain, dominated ones dropped
        cands = []
        for m in elem_cands[e_best]:
            mi = m & r
            g = mi.bit_count()
            if g:
                cands.append((g, mi))
        cands.sort(reverse=True)
        kept_masks = []
        for g, mi in cands:
            for km in kept_masks:
                if mi | km == km:
                    break
            else:
                kept_masks.append(mi)
        for mi in kept_masks:
            dfs(r & ~mi, depth + 1)
            if depth + 1 >= best:
                return

    dfs(rem, 0)
    return forced + best


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    it = iter(nums)
    t = next(it)
    out = []
    for _ in range(t):
        try:
            U = next(it)
            M = next(it)
        except StopIteration:
            break
        masks = []
        for _ in range(M):
            try:
                k = next(it)
            except StopIteration:
                k = 0
            m = 0
            for _ in range(k):
                try:
                    e = next(it)
                except StopIteration:
                    break
                if 0 <= e < U:
                    m |= 1 << e
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    # Graded runs provide /input/<id>.in and expect /output/<id>.out;
    # local runs use stdin/stdout. Support both.
    try:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = run(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(run(data))


if __name__ == "__main__":
    main()

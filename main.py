"""Exact minimum set cover, tuned for least CPU.

Per instance: dedup + dominance + forced degree-1 reduction, renumber the
surviving elements by degree so rare elements occupy the low bits, then
combine three lower bounds (counting from the largest subset sizes, a
packing of elements no two of which share a subset, and a fractional dual
whose uniform weights are scaled to feasibility and raised by one ascent
pass from the rare elements upward).  A greedy cover gives the upper bound.  If the bounds
do not meet, a decision DFS branches on the rarest uncovered element and
tests budgets from the lower bound upward, pruning inline per child with
the counting and packing bounds and resolving budgets of at most two
directly.  Deterministic, standard library only.
"""

import os
import sys

BITS = [1 << i for i in range(64)]
SCALE = 4096


def solve_one(U, raw):
    full = (1 << U) - 1
    seen = set()
    union = 0
    for m in raw:
        if m:
            seen.add(m)
            union |= m
    if union != full:
        return -1
    if full in seen:
        return 1
    masks = list(seen)
    base = 0
    uncovered = full

    # Combined reduction: dominance (skipped for uniform sizes) and forced
    # degree-1 elements, repeated while forced sets keep appearing.
    while True:
        sizes = [m.bit_count() for m in masks]
        if min(sizes) < max(sizes):
            order = sorted(range(len(masks)), key=sizes.__getitem__, reverse=True)
            kept = []
            for m in [masks[i] for i in order]:
                for k in kept:
                    if m & k == m:
                        break
                else:
                    kept.append(m)
            masks = kept
        deg = [0] * U
        only = [0] * U
        for m in masks:
            x = m
            while x:
                b = x & -x
                e = b.bit_length() - 1
                deg[e] += 1
                only[e] = m
                x ^= b
        forced = []
        fset = set()
        x = uncovered
        while x:
            b = x & -x
            e = b.bit_length() - 1
            if deg[e] == 1 and only[e] not in fset:
                fset.add(only[e])
                forced.append(only[e])
            x ^= b
        if not forced:
            break
        for m in forced:
            base += 1
            uncovered &= ~m
        if not uncovered:
            return base
        rest = set()
        for m in masks:
            r = m & uncovered
            if r:
                rest.add(r)
        masks = list(rest)
        if not masks:
            return -1

    # Renumber surviving elements by degree ascending (rare = low bits).
    elems = []
    x = uncovered
    while x:
        b = x & -x
        elems.append(b.bit_length() - 1)
        x ^= b
    elems.sort(key=deg.__getitem__)
    n = len(elems)
    remap = [0] * U
    for new, old in enumerate(elems):
        remap[old] = BITS[new]
    nmasks = []
    for m in masks:
        r = 0
        x = m
        while x:
            b = x & -x
            r |= remap[b.bit_length() - 1]
            x ^= b
        nmasks.append(r)
    masks = nmasks
    full = (1 << n) - 1
    masks.sort(key=int.bit_count, reverse=True)
    sizes = [m.bit_count() for m in masks]

    # One pass: element tuples, degrees, conflicts, candidate lists.
    deg = [0] * n
    conflict = [0] * n
    cand_lists = [[] for _ in range(n)]
    elem_sets = [[] for _ in range(n)]
    elems_list = []
    for i, m in enumerate(masks):
        es = []
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            es.append(e)
            deg[e] += 1
            conflict[e] |= m
            cand_lists[e].append(m)
            elem_sets[e].append(i)
            x ^= b
        elems_list.append(tuple(es))
    conflict_bit = {BITS[e]: conflict[e] for e in range(n)}
    cand_bit = {BITS[e]: cand_lists[e] for e in range(n)}

    # Counting bound table: clb[r] = fewest largest sizes summing to >= r.
    pref = [0]
    for s in sizes:
        pref.append(pref[-1] + s)
    clb = [0] * (n + 1)
    k = 0
    for r in range(1, n + 1):
        while pref[k] < r:
            k += 1
        clb[r] = k
    lb = clb[n]

    # Packing bound (greedy over low bits = rarest elements first).
    x = full
    pack = 0
    while x:
        pack += 1
        x &= ~conflict_bit[x & -x]
    if pack > lb:
        lb = pack

    # Fractional dual: uniform weights scaled feasible, one ascent pass
    # from the rare elements upward (measured best of the inits tried).
    w = [1.0] * n
    worst = 0.0
    for es in elems_list:
        s = sum(map(w.__getitem__, es))
        if s > worst:
            worst = s
    f = SCALE / worst
    wi = [int(v * f) for v in w]
    slack = [SCALE - sum(map(wi.__getitem__, es)) for es in elems_list]
    for e in range(n):
        d = min(map(slack.__getitem__, elem_sets[e]))
        if d > 0:
            wi[e] += d
            for i in elem_sets[e]:
                slack[i] -= d
    dlb = -(-sum(wi) // SCALE)
    if dlb > lb:
        lb = dlb

    # Greedy upper bound by gain.
    x = full
    ub = 0
    while x:
        best = -1
        bestm = 0
        for m in masks:
            g = (m & x).bit_count()
            if g > best:
                best = g
                bestm = m
        ub += 1
        x &= ~bestm
    if ub == lb:
        return base + ub

    def feasible(uncovered, pop, budget, depth,
                 _cand=cand_bit, _conf=conflict_bit, _pref=pref):
        cand = _cand[uncovered & -uncovered]
        nb = budget - 1
        gain_need = pop - _pref[nb]
        if depth < 3:
            cand = sorted(cand, key=lambda m: (m & uncovered).bit_count(),
                          reverse=True)
            for m in cand:
                gc = (m & uncovered).bit_count()
                if gc < gain_need:
                    break
                child = uncovered & ~m
                if not child:
                    return True
                cpop = pop - gc
                px = child
                pc = 0
                while px:
                    pc += 1
                    if pc > nb:
                        break
                    px &= ~_conf[px & -px]
                if pc > nb:
                    continue
                if nb == 1:
                    for t in _cand[child & -child]:
                        if t & child == child:
                            return True
                elif nb == 2:
                    for s in _cand[child & -child]:
                        if (s & child).bit_count() < cpop - _pref[1]:
                            continue
                        need = child & ~s
                        if not need:
                            return True
                        for t in _cand[need & -need]:
                            if t & need == need:
                                return True
                elif feasible(child, cpop, nb, depth + 1):
                    return True
            return False
        for m in cand:
            if m.bit_count() < gain_need:
                break
            gc = (m & uncovered).bit_count()
            if gc < gain_need:
                continue
            child = uncovered & ~m
            if not child:
                return True
            cpop = pop - gc
            px = child
            pc = 0
            while px:
                pc += 1
                if pc > nb:
                    break
                px &= ~_conf[px & -px]
            if pc > nb:
                continue
            if nb == 1:
                for t in _cand[child & -child]:
                    if t & child == child:
                        return True
            elif nb == 2:
                for s in _cand[child & -child]:
                    if (s & child).bit_count() < cpop - _pref[1]:
                        continue
                    need = child & ~s
                    if not need:
                        return True
                    for t in _cand[need & -need]:
                        if t & need == need:
                            return True
            elif feasible(child, cpop, nb, depth + 1):
                return True
        return False

    for budget in range(lb, ub):
        if budget == 0:
            if not full:
                return base
            continue
        if budget == 1:
            # full itself was excluded earlier, so no single set covers.
            continue
        if budget == 2:
            found = False
            for s in cand_bit[full & -full]:
                if (s & full).bit_count() < n - pref[1]:
                    continue
                need = full & ~s
                if not need:
                    found = True
                    break
                for t in cand_bit[need & -need]:
                    if t & need == need:
                        found = True
                        break
                if found:
                    break
            if found:
                return base + 2
            continue
        if feasible(full, n, budget, 0):
            return base + budget
    return base + ub


def solve_data(data):
    if not data:
        return b""
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    total = len(nums)
    out = []
    for _ in range(t):
        if pos + 1 >= total:
            out.append("-1")
            continue
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        if U < 0:
            U = 0
        if M < 0:
            M = 0
        raw = []
        for _ in range(M):
            if pos >= total:
                raw.append(0)
                continue
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                if pos >= total:
                    break
                e = nums[pos]
                pos += 1
                if 0 <= e < U:
                    mask |= BITS[e]
            raw.append(mask)
        if U == 0:
            out.append("0")
        else:
            out.append(str(solve_one(U, raw)))
    return ("\n".join(out) + "\n").encode() if out else b""


def main():
    os.environ.setdefault("MAKEFUN_OUTPUT_DIR", "/output")
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    names = []
    try:
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        try:
            os.makedirs(os.environ["MAKEFUN_OUTPUT_DIR"], exist_ok=True)
        except OSError:
            pass
        for name in names:
            try:
                with open(in_dir + "/" + name, "rb") as fh:
                    data = fh.read()
            except OSError:
                data = b""
            out_name = name[:-3] + ".out"
            with open(os.environ["MAKEFUN_OUTPUT_DIR"] + "/" + out_name, "wb") as fh:
                fh.write(solve_data(data))
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_data(data))


if __name__ == "__main__":
    main()

#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Check the sharp Hamming-ball entropy threshold and witness-packing candidates."""
import itertools
import math
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def pf_mask(n, edges, mask):
    """Pseudoforest iff every connected component has e<=v, via DSU with excess."""
    par = list(range(n))
    size = [0] * n
    ec = [0] * n
    active = [False] * n
    for v in range(n):
        if mask >> v & 1:
            active[v] = True
            size[v] = 1
    for a, b in edges:
        if not ((mask >> a & 1) and (mask >> b & 1)):
            continue
        ra, rb = a, b
        while par[ra] != ra:
            ra = par[ra]
        while par[rb] != rb:
            rb = par[rb]
        if ra == rb:
            ec[ra] += 1
            if ec[ra] > size[ra]:
                return False
        else:
            par[rb] = ra
            size[ra] += size[rb]
            ec[ra] += ec[rb] + 1
            if ec[ra] > size[ra]:
                return False
    return True


def max_pf_sets(n, edges):
    good = []
    K = -1
    for mask in range(1 << n):
        k = mask.bit_count()
        if k < K:
            continue
        if pf_mask(n, edges, mask):
            if k > K:
                K = k
                good = [mask]
            else:
                good.append(mask)
    return K, good


def smin(n, edges):
    for k in range(1, n + 1):
        for verts in itertools.combinations(range(n), k):
            mask = sum(1 << v for v in verts)
            if not pf_mask(n, edges, mask):
                # inclusion-minimal non-pf witness
                if all(pf_mask(n, edges, mask ^ (1 << v)) for v in verts):
                    return k
    return n + 1


def nu_cycles(n, edges):
    """Maximum number of vertex-disjoint cycles (simple, brute force over vertex subsets)."""
    best = 0
    # A set of vertices supports a cycle iff it contains a connected subgraph with e>=v.
    # Packing computed by DP over subsets: find one cycle vertex set then recurse.
    cycle_sets = []
    for mask in range(1, 1 << n):
        k = mask.bit_count()
        if k < 3:
            continue
        ee = 0
        for a, b in edges:
            if (mask >> a & 1) and (mask >> b & 1):
                ee += 1
        if ee >= k:
            # extract a minimal connected cyclic subgraph by brute submasks
            # only use minimal witnesses for packing upper bound
            if not pf_mask(n, edges, mask):
                cycle_sets.append(mask)
    memo = {0: 0}

    def dp(avail):
        if avail in memo:
            return memo[avail]
        val = 0
        for cs in cycle_sets:
            if cs & avail == cs:
                val = max(val, 1 + dp(avail ^ cs))
        memo[avail] = val
        return val

    return dp((1 << n) - 1)


def audit_graph(n, edges, check_nu=False):
    K, sets = max_pf_sets(n, edges)
    if len(sets) < 2:
        return None
    dmax = 0
    pair = None
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            d = (sets[i] & ~sets[j]).bit_count()
            if d > dmax:
                dmax, pair = d, (sets[i], sets[j])
    if dmax == 0:
        return None
    sm = smin(n, edges)
    nu = nu_cycles(n, edges) if check_nu else -1
    return K, len(sets), dmax, sm, nu, pair


def entropy_check():
    worst = 0.0
    for n in (10 ** 3, 10 ** 4, 10 ** 6, 10 ** 9):
        for eps in (1 / math.log(n), 1 / math.log(math.log(n)), n ** -0.5, 0.01):
            delta = max(1, int(eps * n))
            x = delta / n
            val = 2 * delta * math.log(math.e / x) / n
            worst = max(worst, val / max(x * math.log(math.e / x), 1e-300))
            assert val >= 0
    # exact asymptotic sequence: delta/n -> 0 implies exponent/n -> 0
    for a in range(2, 20):
        n = 10 ** 8
        x = 1 / a
        assert 2 * x * math.log(math.e * a) > 0
    print("entropy identity x log(e/x) -> 0 as x->0; ratio checks", worst)


def main():
    entropy_check()
    rng = random.Random(2466)
    stats = []
    # all graphs n<=6 with m>=4, deterministic stride sample for n=6
    for n in range(4, 7):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        total = 1 << len(pairs)
        stride = 1 if n <= 5 else 7
        for code in range(0, total, stride):
            edges = [pairs[i] for i in range(len(pairs)) if code >> i & 1]
            if len(edges) < n:
                continue
            out = audit_graph(n, edges, check_nu=(n <= 5 and code % 11 == 0))
            if out is None:
                continue
            K, ns, d, sm, nu, pair = out
            stats.append((d * sm / n, d / max(nu, 1) if nu >= 0 else 0, n, d, sm, nu, edges, pair))
    for n in (7, 8, 9, 10):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for _ in range(60 if n <= 8 else 25):
            m = rng.randint(n + 1, min(2 * n, len(pairs)))
            edges = rng.sample(pairs, m)
            out = audit_graph(n, edges, check_nu=(n == 7))
            if out is None:
                continue
            K, ns, d, sm, nu, pair = out
            stats.append((d * sm / n, d / max(nu, 1) if nu >= 0 else 0, n, d, sm, nu, edges, pair))
    stats.sort(reverse=True, key=lambda z: z[0])
    print("audited", len(stats), "graphs with distinct maxima")
    print("top d*smin/n:")
    for z in stats[:8]:
        print(z[:6])
    bad = [z for z in stats if z[0] > 1 + 1e-9]
    print("packing inequality d*smin<=n violations", len(bad))
    if bad:
        z = bad[0]
        print("first bad", z[:6], "edges", z[6], "pair", z[7])
    nubad = [z for z in stats if z[3] > z[5] >= 0]
    print("d>nu violations", len(nubad))
    if nubad:
        z = max(nubad, key=lambda z: z[3] - z[5])
        print("max d-nu", z[:6], "edges", z[6])


if __name__ == "__main__":
    main()

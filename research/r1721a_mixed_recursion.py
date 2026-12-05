# -*- coding: utf-8 -*-
"""R1721-A: does the deletion-contraction induction close for Delta_{ef}?

Since  Z_G = Z_{G-g} + t Z_{G/g}  (g not a loop), each of the four minors
satisfies  z_ij(G) = z_ij(G-g) + t z_ij(G/g), hence

    Delta_{ef}(G) = Delta_{ef}(G-g) + t^2 Delta_{ef}(G/g) + t * M_g ,
    M_g := z10' z01'' + z01' z10'' - z00' z11'' - z11' z00''

with ' on G-g and '' on G/g.  So Delta >=_coeff 0 for all graphs follows by
double induction on m provided  M_g >=_coeff 0  for SOME g not in {e,f}.
This script measures the sign of M_g for every g.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1720a_plucker import zS, pmul, psub  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def padd(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return r


def contract_edge(edges, idx):
    """contract edges[idx]; return (new_edges, old->new index map or None if loop)."""
    u, v = edges[idx]
    merged = []
    for i, (a, b) in enumerate(edges):
        if i == idx:
            merged.append(None)
            continue
        na = u if a == v else a
        nb = u if b == v else b
        if na == nb:
            merged.append(None)          # loop: never in a forest
        else:
            merged.append((na, nb))
    new_edges = [e for e in merged if e is not None]
    mp = {}
    j = 0
    for i, e in enumerate(merged):
        if e is None:
            mp[i] = None
        else:
            mp[i] = j
            j += 1
    # relabel vertices to 0..n-2
    verts = sorted({x for e in new_edges for x in e})
    lab = {x: i for i, x in enumerate(verts)}
    new_edges = [(lab[a], lab[b]) for (a, b) in new_edges]
    return new_edges, mp, len(verts)


def z_of(edges, e, f):
    """(z00,z10,z01,z11) on the graph given by `edges`, with e,f indices or None (dead)."""
    if e is None:
        # e is a loop: no forest uses it -> z00 = Z, z10 = 0, z01 = Z_f, z11 = 0
        pass
    if e is None and f is None:
        Z = zS(len({x for ed in edges for x in ed}) or 1, edges, set(), set())
        return Z, [0], [0], [0]
    if e is None:
        n = (max(max(ed) for ed in edges) + 1) if edges else 1
        Z = zS(n, edges, {f}, set())
        return Z, [0], zS(n, edges, set(), {f}), [0]
    if f is None:
        n = (max(max(ed) for ed in edges) + 1) if edges else 1
        Z = zS(n, edges, {e}, set())
        return Z, zS(n, edges, set(), {e}), [0], [0]
    n = (max(max(ed) for ed in edges) + 1) if edges else 1
    return (zS(n, edges, {e, f}, set()),
            zS(n, edges, {f}, {e}),
            zS(n, edges, {e}, {f}),
            zS(n, edges, set(), {e, f}))


def delta_of(edges, e, f):
    z00, z10, z01, z11 = z_of(edges, e, f)
    return psub(pmul(z10, z01), pmul(z00, z11)), (z00, z10, z01, z11)


def Mg(edges, e, f, g):
    """mixed invariant for the recursion on edge g."""
    nE = len(edges)
    # prime: delete g
    E1 = [ed for i, ed in enumerate(edges) if i != g]
    e1 = e if e < g else e - 1
    f1 = f if f < g else f - 1
    d1, z1 = delta_of(E1, e1, f1)
    # double prime: contract g
    E2, mp, n2 = contract_edge(edges, g)
    e2, f2 = mp[e], mp[f]
    d2, z2 = delta_of(E2, e2, f2)
    z00a, z10a, z01a, z11a = z1
    z00b, z10b, z01b, z11b = z2
    M = psub(padd(pmul(z10a, z01b), pmul(z01a, z10b)),
             padd(pmul(z00a, z11b), pmul(z11a, z00b)))
    # identity check: d == d1 + t^2 d2 + t M
    lhs = d1
    # t^2 * d2
    t2d2 = [0, 0] + d2
    rhs = padd(padd(lhs, t2d2), [0] + M)
    return M, rhs


def main():
    rng = random.Random(31)
    tot = 0
    neg = []
    mismatch = 0
    tests = []
    tests.append(("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]))
    tests.append(("K4+e", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)] + [(0, 1)]))
    tests.append(("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]))
    tests.append(("W4", 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)]))
    tests.append(("Q3", 8, [(v, v ^ (1 << k)) for v in range(8) for k in range(3) if v < (v ^ (1 << k))]))
    for _ in range(10):
        n = rng.randint(4, 6)
        m = rng.randint(4, 8)
        edges = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            edges.append((u, v))
        tests.append(("rand", n, edges))

    for (tag, n, edges) in tests:
        allneg = True
        for e, f in itertools.combinations(range(len(edges)), 2):
            d, _ = delta_of(edges, e, f)
            for g in range(len(edges)):
                if g == e or g == f:
                    continue
                M, rhs = Mg(edges, e, f, g)
                tot += 1
                if rhs != d:
                    mismatch += 1
                    if mismatch <= 3:
                        print("  RECURSION MISMATCH %s e=%d f=%d g=%d" % (tag, e, f, g))
                if any(c < 0 for c in M):
                    neg.append((tag, e, f, g, M))
                else:
                    allneg = False
        print("%-6s n=%d m=%2d  M_g: %s" % (tag, n, len(edges),
              "all nonneg" if allneg else "some NEG", ), flush=True)
    print("\nM_g instances %d ; recursion mismatches %d ; M_g with a negative coefficient %d"
          % (tot, mismatch, len(neg)))
    for r in neg[:8]:
        print("   NEG", r[0], "e=%d f=%d g=%d M=%s" % (r[1], r[2], r[3], r[4]))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1721a_mixed.json'), 'w', encoding='utf-8') as fh:
        json.dump(dict(tested=tot, mismatch=mismatch, neg=len(neg),
                       examples=neg[:8]), fh, indent=2)


if __name__ == '__main__':
    main()

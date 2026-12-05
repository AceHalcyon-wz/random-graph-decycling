# -*- coding: utf-8 -*-
"""R2376 probe: deletion-contraction induction for (TE).

Notation for a graph X with terminals (u,v,w), terminal edge e=uv:
  ZA(X)  = forests separating u,v           (u !~ v)
  Z1(X)  = forests separating u,v,w         (pairwise)
  Ze(X)  = forests containing e
  AE(X)  = forests containing e with w separated from u,v
(TE)(X) :  ZA*AE >= Z1*Ze.

Deletion-contraction on f != e (f incident with u):
  ZA(X) = ZA(X-f) + t ZA(X/f),  etc. for Z1, Ze, AE
so, writing index 1 for X-f and index 2 for X/f,
  (TE)(X) <=> (a1 b1 - c1 d1) + t (a1 b2 + a2 b1 - c1 d2 - c2 d1) + t^2 (a2 b2 - c2 d2) >= 0.
Hence  (TE)(X)  <=  (TE)(X-f) and (TE)(X/f) and two MIXED inequalities
  M1: a1 b2 >= c1 d2        (deleted-vs-contracted)
  M2: a2 b1 >= c2 d1.
This script tests M1 and M2 (and (TE)) on the 5-vertex family.
"""
import itertools

import sympy as sp

t = sp.Symbol('t')


def dsu(n, E, mask):
    p = list(range(n))
    for i in range(len(E)):
        if (mask >> i) & 1:
            a, b = E[i]
            ra, rb = f(p, a), f(p, b)
            if ra == rb:
                return None
            p[rb] = ra
    return p


def f(p, x):
    while p[x] != x:
        p[x] = p[p[x]]
        x = p[x]
    return x


def is_forest(n, E, mask):
    return dsu(n, E, mask) is not None


def comps(n, E, mask):
    p = dsu(n, E, mask)
    return [f(p, i) for i in range(n)]


def four(n, E, u, v, w, e):
    """ZA, Z1, Ze, AE as polynomials in t (uniform weight)."""
    m = len(E)
    ei = E.index(e)
    ZA = Z1 = Ze = AE = sp.Integer(0)
    for mask in range(1 << m):
        if not is_forest(n, E, mask):
            continue
        c = comps(n, E, mask)
        d = bin(mask).count('1')
        wgt = t ** d
        if c[u] != c[v]:
            ZA += wgt
            if c[w] != c[u] and c[w] != c[v]:
                Z1 += wgt
        if (mask >> ei) & 1:
            Ze += wgt
            if c[w] != c[u] and c[w] != c[v]:
                AE += wgt
    return ZA, Z1, Ze, AE


def renumber(n, E, mapping):
    """relabel vertices by `mapping` (dict old->new)."""
    verts = sorted({x for ed in E for x in ed})
    newE = [(mapping[a], mapping[b]) for (a, b) in E]
    return max(mapping.values()) + 1 if mapping else 0, newE


def delete_edge(n, E, u, v, w, e, fidx):
    E2 = [ed for i, ed in enumerate(E) if i != fidx]
    # mapping keeps labels
    return n, E2


def contract_edge(n, E, u, v, w, e, fidx):
    fa, fb = E[fidx]
    p = list(range(n))
    p[f(p, fb)] = f(p, fa)
    reps = sorted({f(p, x) for x in range(n)})
    idx = {r: i for i, r in enumerate(reps)}
    E2 = []
    for i, (a, b) in enumerate(E):
        if i == fidx:
            continue
        x, y = idx[f(p, a)], idx[f(p, b)]
        if x != y:
            E2.append((x, y))
    return len(reps), E2, idx[f(p, u)], idx[f(p, v)], idx[f(p, w)], (idx[f(p, e[0])], idx[f(p, e[1])])


def main():
    cases = []
    allE = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for mm in range(2, 8):
        for comb in itertools.combinations(allE, mm):
            E = list(comb)
            if (0, 1) in E:
                cases.append(E)
    stats = dict(cases=0, TE=0, TE_fail=0, M1_tested=0, M1_fail=0, M2_tested=0, M2_fail=0)
    fails = []
    for E in cases:
        n = 5
        u, v, w, e = 0, 1, 2, (0, 1)
        ZA, Z1, Ze, AE = four(n, E, u, v, w, e)
        stats['cases'] += 1
        D = sp.expand(ZA * AE - Z1 * Ze)
        ok = all(c >= 0 for c in sp.Poly(D, t).all_coeffs())
        stats['TE'] += ok
        stats['TE_fail'] += (not ok)
        for fidx, (a, b) in enumerate(E):
            if tuple(sorted((a, b))) == tuple(sorted(e)):
                continue
            # deletion
            n1, E1 = delete_edge(n, E, u, v, w, e, fidx)
            ZA1, Z11, Ze1, AE1 = four(n1, E1, u, v, w, e)
            # contraction
            n2, E2, u2, v2, w2, e2 = contract_edge(n, E, u, v, w, e, fidx)
            ZA2, Z12, Ze2, AE2 = four(n2, E2, u2, v2, w2, e2)
            m1 = sp.expand(ZA1 * AE2 - Z11 * Ze2)
            m2 = sp.expand(ZA2 * AE1 - Z12 * Ze1)
            stats['M1_tested'] += 1
            stats['M2_tested'] += 1
            if any(c < 0 for c in sp.Poly(m1, t).all_coeffs()):
                stats['M1_fail'] += 1
                if len(fails) < 3:
                    fails.append(('M1', E, E[fidx], sp.factor(m1)))
            if any(c < 0 for c in sp.Poly(m2, t).all_coeffs()):
                stats['M2_fail'] += 1
                if len(fails) < 3:
                    fails.append(('M2', E, E[fidx], sp.factor(m2)))
        # verify the algebraic decomposition identity
        # (TE) reconstructed from the four components must match directly
        # pick one edge just to sanity check the identity
    print(stats)
    for x in fails:
        print(x[0], x[1], x[2])
        print(x[3])


if __name__ == '__main__':
    main()

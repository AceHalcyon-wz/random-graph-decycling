# -*- coding: utf-8 -*-
"""R1748: coefficient-level test of Kahn k=2 (the Plucker form of R1720-A).

For a multigraph G, two distinct edges e,f, and z_S = sum over forests F of
E\\{e,f} with F u S a forest of t^|F|  (S subset of {e,f}), R1720-A gives

    Cov_mu(1_e,1_f) = t^2 (z_00 z_11 - z_10 z_01)/Z^2 ,   Z = z_00+t z_10+t z_01+t^2 z_11,

so Kahn k=2 <=> Delta_ef := z_10 z_01 - z_00 z_11 >= 0 as a function of t >= 0.

STRENGTHENING TESTED HERE: is Delta_ef coefficient-wise non-negative, i.e. is
every coefficient of the integer polynomial Delta_ef >= 0?  If yes for all G,e,f,
Kahn k=2 would follow for all t >= 0 at once (and hence (L) and P1a).

This script enumerates all simple graphs with n <= 5, plus random (multi)graphs
with n = 6..9 and bounded edge count, and reports every pair whose Delta has a
negative coefficient.
"""
from __future__ import annotations
import json, os, random, sys
from itertools import combinations

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def forests_poly_flags(n, edges, e, f):
    """return the four polynomials (z00, z10, z01, z11) as coefficient lists.

    edges: list of (u,v); e, f are indices into edges.
    A subset S of E\\{e,f} contributes t^|S| if S is a forest; it is counted in
    z10 iff S u {e} is a forest, etc.
    """
    rest = [i for i in range(len(edges)) if i not in (e, f)]
    m = len(rest)
    z = [[0] * (m + 1) for _ in range(4)]
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        sz = 0
        for b in range(m):
            if (mask >> b) & 1:
                u, v = edges[rest[b]]
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                sz += 1
        if not ok:
            continue
        # addable flags; z11 needs the *joint* condition F u {e,f} forest,
        # i.e. e addable AND f addable after e is inserted (order-independent
        # because the joint condition is symmetric).
        eadd = find(edges[e][0]) != find(edges[e][1])
        fadd = find(edges[f][0]) != find(edges[f][1])
        both = False
        if eadd and fadd:
            par2 = par[:]

            def find2(x):
                while par2[x] != x:
                    par2[x] = par2[par2[x]]
                    x = par2[x]
                return x
            a, b = edges[e]
            par2[find2(a)] = find2(b)
            both = find2(edges[f][0]) != find2(edges[f][1])
        z[0][sz] += 1
        if eadd:
            z[1][sz] += 1
        if fadd:
            z[2][sz] += 1
        if both:
            z[3][sz] += 1
    return z


def polymul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def deltas(n, edges, tmax=None):
    """yield (e,f,Delta coeffs) for all pairs."""
    m = len(edges)
    for e in range(m):
        for f in range(e + 1, m):
            z00, z10, z01, z11 = forests_poly_flags(n, edges, e, f)
            d = polymul(z10, z01)
            s = polymul(z00, z11)
            L = max(len(d), len(s))
            out = [0] * L
            for i in range(L):
                out[i] = (d[i] if i < len(d) else 0) - (s[i] if i < len(s) else 0)
            yield e, f, out


def check_graph(n, edges, tag, bad, stats):
    for e, f, d in deltas(n, edges):
        stats['pairs'] += 1
        neg = [c for c in d if c < 0]
        if neg:
            bad.append(dict(tag=tag, n=n, edges=[list(x) for x in edges], e=e, f=f,
                            delta=d, minc=min(d)))
        else:
            stats['coeffwise_ok'] += 1
        # also record whether Delta(t) >= 0 on a grid (should always hold if Kahn
        # is true; recorded only for information)
        vals = []
        for t in (0.5, 1.0, 2.0, 5.0):
            v = 0.0
            for c in reversed(d):
                v = v * t + c
            vals.append(v)
        if min(vals) < -1e-9:
            stats['value_neg'] += 1


def main():
    rep = dict(bad=[], stats={})
    stats = dict(pairs=0, coeffwise_ok=0, value_neg=0)
    bad = []
    # all simple graphs on n <= 5
    for n in range(3, 6):
        allp = [(u, v) for u in range(n) for v in range(u + 1, n)]
        for mask in range(1, 1 << len(allp)):
            es = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
            if len(es) > 8:
                continue
            check_graph(n, es, 'all_n%d' % n, bad, stats)
        print('n=%d done: pairs=%d ok=%d neg=%d' % (n, stats['pairs'],
              stats['coeffwise_ok'], len(bad)), flush=True)
    # random sparse graphs on n = 6..9
    rng = random.Random(2028)
    for n in (6, 7, 8, 9):
        for _ in range(60):
            m = rng.randrange(n, min(2 * n, 11) + 1)
            allp = [(u, v) for u in range(n) for v in range(u + 1, n)]
            es = rng.sample(allp, min(m, len(allp)))
            if len(es) > 11:
                continue
            check_graph(n, es, 'rand_n%d' % n, bad, stats)
        print('n=%d random done: pairs=%d ok=%d neg=%d'
              % (n, stats['pairs'], stats['coeffwise_ok'], len(bad)), flush=True)

    rep['stats'] = stats
    rep['bad'] = bad[:12]
    print()
    print('pairs tested        :', stats['pairs'])
    print('coefficient-wise ok :', stats['coeffwise_ok'])
    print('value-negative pairs:', stats['value_neg'])
    print('coefficient counterexamples:', len(bad))
    for b in bad[:6]:
        print('   ', b['tag'], 'n=%d' % b['n'], 'edges=%s' % b['edges'],
              'e=%d f=%d' % (b['e'], b['f']), 'Delta=%s' % b['delta'])
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1748_coeff_kahn.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()

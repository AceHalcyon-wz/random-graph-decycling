# -*- coding: utf-8 -*-
"""R2341: randomized counterexample search for the cross lemma and for
Bcal>=0, with independent integer multiplicities (no symbolic algebra).

For random simple graphs U on n<=6 vertices, random multiplicity vectors,
and each edge e: compute Cross(U,e)=B(V_{U-e},V_{U/e}) as a polynomial in t
and check all coefficients >=0.  Also check Bcal_U = Q(V_U) >= 0."""
import json
import os
import random
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402
from A_sum_general import fam_data, is_forest             # noqa: E402

NEG = []


def forests(E, n):
    out = []
    for mask in range(1 << len(E)):
        F = frozenset(i for i in range(len(E)) if (mask >> i) & 1)
        if is_forest(F, E, n):
            out.append(F)
    return out


def V(E, n, M, zvars=None, zval=None):
    FS = forests(E, n)
    gens = [sp.Integer(0)]*6
    for F in FS:
        w = sp.Integer(1)
        if zvars is not None:
            for i in F:
                w *= zvars[i]
        d = fam_data(F, E, n, M)
        for j in range(6):
            gens[j] += w*d[j]
    return gens


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(x, y)))
                      - Qv(x)-Qv(y))/2)


def contract(E, n, k):
    a, b = E[k]
    newlab, nxt = {}, 0
    for v in range(n):
        if v == b:
            continue
        newlab[v] = nxt
        nxt += 1
    newlab[b] = newlab[a]
    En = [(newlab[u], newlab[v]) for i, (u, v) in enumerate(E) if i != k]
    return En, nxt


def poly_min(poly, syms):
    p = sp.Poly(sp.expand(poly), *syms)
    vals = [int(x) for x in p.coeffs()]
    return min(vals), len(vals)


def main():
    rng = random.Random(20261125)
    tot = 0
    cross_bad = 0
    bcal_bad = 0
    worst = None
    cases = 0
    for trial in range(120):
        n = rng.randint(3, 6)
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        m = rng.randint(1, min(7, len(poss)))
        E = rng.sample(poss, m)
        M = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n)]
        # Bcal
        VU = V(E, n, M)
        mn, nt = poly_min(Qv(VU), [tv])
        cases += 1
        if mn < 0:
            bcal_bad += 1
            print('BCAL NEG', n, E, M, mn, flush=True)
        for k in range(m):
            Em = [E[i] for i in range(m) if i != k]
            Ec, nc = contract(E, n, k)
            a, b = E[k]
            ml = []
            for v in range(n):
                if v == b:
                    continue
                ml.append(tuple(M[a][i]+M[b][i] for i in range(3))
                          if v == a else M[v])
            V1 = V(Em, n, M)
            V2 = V(Ec, nc, ml)
            Cr = Bv(V1, V2)
            mn, nt = poly_min(Cr, [tv])
            tot += 1
            if mn < 0:
                cross_bad += 1
                if worst is None or mn < worst[0]:
                    worst = (mn, n, E, k, M)
                print('CROSS NEG', n, E, k, M, mn, flush=True)
    rep = {'cases': cases, 'edge_checks': tot,
           'bcal_neg': bcal_bad, 'cross_neg': cross_bad,
           'worst': None if worst is None else {
               'min': worst[0], 'n': worst[1], 'E': worst[2],
               'edge': worst[3], 'M': worst[4]}}
    print(json.dumps(rep, ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, 'cross_random.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()

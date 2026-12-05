# -*- coding: utf-8 -*-
"""R2343: randomized test of the pointwise symmetrized pair lemma
   B(v_F,w_H)+B(v_H,w_F) >= 0
for all forest pairs of U-e, with independent integer multiplicities.
A single negative coefficient kills the pointwise route to the cross lemma."""
import json
import os
import random
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402
from A_sum_general import fam_data, is_forest             # noqa: E402


def forests(E, n):
    out = []
    for mask in range(1 << len(E)):
        F = frozenset(i for i in range(len(E)) if (mask >> i) & 1)
        if is_forest(F, E, n):
            out.append(F)
    return out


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


def poly_min(poly):
    p = sp.Poly(sp.expand(poly), tv)
    vals = [int(x) for x in p.coeffs()]
    return min(vals)


def main():
    rng = random.Random(20261130)
    tot = 0
    neg = 0
    worst = None
    cases = 0
    for trial in range(60):
        n = rng.randint(3, 6)
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        m = rng.randint(1, min(6, len(poss)))
        E = rng.sample(poss, m)
        M = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n)]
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
            FS = forests(Em, n)
            AGm = [fam_data(F, Em, n, M) for F in FS]
            AGc = [fam_data(F, Ec, nc, ml) for F in FS]
            for i in range(len(FS)):
                for j in range(i, len(FS)):
                    if i == j:
                        val = Bv(AGm[i], AGc[i])
                    else:
                        val = sp.expand(Bv(AGm[i], AGc[j])
                                        + Bv(AGm[j], AGc[i]))
                    mn = poly_min(val)
                    tot += 1
                    if mn < 0:
                        neg += 1
                        if worst is None or mn < worst[0]:
                            worst = (mn, n, E, k, M,
                                     sorted(FS[i]), sorted(FS[j]))
        cases += 1
    rep = {'cases': cases, 'pair_checks': tot, 'negative': neg,
           'worst': None if worst is None else {
               'min': worst[0], 'n': worst[1], 'E': worst[2],
               'edge': worst[3], 'M': worst[4], 'F': worst[5],
               'H': worst[6]}}
    print(json.dumps(rep, ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, 'pair_sym_rand.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()

# -*- coding: utf-8 -*-
"""R2345: randomized test of the off-diagonal lemma M01+M10 >= 0 on larger
forests, with numeric multiplicities.  If a negative occurs, the leaf route
of R2342(iii) is dead beyond small graphs."""
import json
import os
import random
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402
from A_sum_general import fam_data                        # noqa: E402


def V(E, n, M):
    k = len(E)
    gens = [sp.Integer(0)]*6
    for mask in range(1 << k):
        F = frozenset(i for i in range(k) if (mask >> i) & 1)
        d = fam_data(F, E, n, M)
        for j in range(6):
            gens[j] += d[j]
    return gens


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(x, y)))
                      - Qv(x)-Qv(y))/2)


def star(c):
    P0, P1, P2 = c
    return (1+(P0+P1+P2)*tv, P0*P1*tv**2, P1*P2*tv**2, P0*P2*tv**2,
            P0*P1*P2*tv**3, sp.Integer(0))


def prod(X, Y):
    g1, a1, b1, c1, e1, D1 = X
    g2, a2, b2, c2, e2, D2 = Y
    return (sp.expand(g1*g2), sp.expand(g2*a1+g1*a2),
            sp.expand(g2*b1+g1*b2), sp.expand(g2*c1+g1*c2),
            sp.expand(g2*e1+g1*e2),
            sp.expand(g2*D1+g1*D2+a1*(b2+c2)+b1*(a2+c2)+c1*(a2+b2)))


def shift(M, w, add):
    out = list(M)
    out[w] = tuple(M[w][i]+add[i] for i in range(3))
    return out


def main():
    rng = random.Random(20261203)
    tot = 0
    neg = 0
    worst = None
    examples = []
    for trial in range(160):
        n = rng.randint(3, 7)
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        rng.shuffle(poss)
        par = list(range(n))

        def f(x, par=par):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        E = []
        for a, b in poss:
            if rng.random() < 0.5 and f(a) != f(b):
                par[f(a)] = f(b)
                E.append((a, b))
        if not E:
            continue
        w = rng.randrange(n)
        M = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n)]
        A = tuple(rng.randint(0, 2) for _ in range(3))
        B = tuple(rng.randint(0, 2) for _ in range(3))
        W = V(E, n, M)
        WA = V(E, n, shift(M, w, A))
        WB = V(E, n, shift(M, w, B))
        WAB = V(E, n, shift(M, w, tuple(A[i]+B[i] for i in range(3))))
        sA, sB = star(A), star(B)
        X = prod(sA, W)
        Y = WA
        M01 = Bv(prod(sB, X), WAB)
        M10 = Bv(prod(sA, WB), prod(sB, WA))
        val = sp.expand(M01+M10)
        vals = [int(x) for x in sp.Poly(val, tv).coeffs()]
        tot += 1
        if min(vals) < 0:
            neg += 1
            if worst is None or min(vals) < worst[0]:
                worst = (min(vals), n, E, w, M, A, B)
            examples.append({'min': min(vals), 'n': n, 'E': E,
                             'w': w, 'M': M, 'A': list(A),
                             'B': list(B)})
    rep = {'forest_cases': tot, 'negative': neg,
           'worst': None if worst is None else {
               'min': worst[0], 'n': worst[1], 'E': worst[2],
               'w': worst[3], 'M': worst[4], 'A': worst[5],
               'B': worst[6]},
           'examples': examples[:5]}
    print(json.dumps(rep, ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, 'leaf_rand.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()

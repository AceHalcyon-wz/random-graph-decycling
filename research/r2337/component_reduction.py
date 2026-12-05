# -*- coding: utf-8 -*-
"""R2346: component reduction of the off-diagonal lemma.

If the marked vertex w lies in the component G1 of a forest G=G1 u G2 and
W2 is the forest sum of G2, then
  M01+M10(G) = g_{W2}^2 * (M01+M10(G1)) + NonNeg,
where NonNeg is a sum of manifestly nonnegative conjugation terms.  Hence
the lemma for forests follows from the lemma for the component of w.
This script verifies the identity (with NonNeg coefficientwise >= 0) on
random disjoint unions."""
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


def pair_sum(E, n, M, w, A, B):
    W = V(E, n, M)
    WA = V(E, n, shift(M, w, A))
    WB = V(E, n, shift(M, w, B))
    WAB = V(E, n, shift(M, w, tuple(A[i]+B[i] for i in range(3))))
    sA, sB = star(A), star(B)
    X = prod(sA, W)
    Y = WA
    M01 = Bv(prod(sB, X), WAB)
    M10 = Bv(prod(sA, WB), prod(sB, WA))
    return sp.expand(M01+M10), W


def main():
    rng = random.Random(20261205)
    tot = 0
    bad = 0
    worst = None
    for trial in range(40):
        n1 = rng.randint(2, 4)
        n2 = rng.randint(1, 3)
        n = n1+n2
        # G1: random tree on 0..n1-1; G2: random forest on n1..n-1
        E1 = []
        par = list(range(n1))

        def f(x, par=par):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        poss1 = [(i, j) for i in range(n1) for j in range(i+1, n1)]
        rng.shuffle(poss1)
        for a, b in poss1:
            if f(a) != f(b):
                par[f(a)] = f(b)
                E1.append((a, b))
                if len(E1) == n1-1:
                    break
        E2 = []
        for i in range(n1, n):
            if rng.random() < 0.7:
                E2.append((rng.randrange(n1, i), i)) if i > n1 else None
        E = E1+E2
        w = rng.randrange(n1)
        M = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n)]
        A = tuple(rng.randint(0, 2) for _ in range(3))
        B = tuple(rng.randint(0, 2) for _ in range(3))
        full, Wfull = pair_sum(E, n, M, w, A, B)
        comp, _ = pair_sum(E1, n1, M[:n1], w, A, B)
        W2 = V(E2, n, M)
        gW2 = W2[0]
        rem = sp.expand(full - gW2**2*comp)
        vals = [int(x) for x in sp.Poly(rem, tv).coeffs()]
        tot += 1
        if min(vals) < 0:
            bad += 1
            if worst is None or min(vals) < worst:
                worst = min(vals)
    rep = {'cases': tot, 'negative_remainder': bad, 'worst_min': worst}
    print(json.dumps(rep, ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, 'component_reduction.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()

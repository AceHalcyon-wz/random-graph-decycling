# -*- coding: utf-8 -*-
"""R2342: the two-by-two off-diagonal lemma for the leaf induction.

For a graph G with marked vertex w, forest sum W (polynomial in z), external
star A and leaf star B, set X = starA (x) W, Y = W^{+A} and test
   M01 + M10 = B(starB (x) X, Y^{+B}) + B(X^{+B}, starB (x) Y) >= 0
coefficientwise in t and z, with integer multiplicities."""
import json
import os
import random
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402
from A_sum_general import fam_data, is_forest             # noqa: E402

z = sp.symbols('z0 z1 z2 z3 z4 z5')


def forests(E, n):
    out = []
    for mask in range(1 << len(E)):
        F = frozenset(i for i in range(len(E)) if (mask >> i) & 1)
        if is_forest(F, E, n):
            out.append(F)
    return out


def V(E, n, M):
    FS = forests(E, n)
    gens = [sp.Integer(0)]*6
    for F in FS:
        w = sp.Integer(1)
        for i in F:
            w *= z[i]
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


def star(c):
    s = sp.symbols('s0 s1 s2')
    return None


def starv(c):
    # local star vector (g,al,be,ga,ep,0)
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


def check_case(name, E, n, w, rng, trials=6):
    reps = []
    for tr in range(trials):
        M = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n)]
        A = tuple(rng.randint(0, 2) for _ in range(3))
        B = tuple(rng.randint(0, 2) for _ in range(3))
        W = V(E, n, M)
        WA = V(E, n, shift(M, w, A))
        WB = V(E, n, shift(M, w, B))
        WAB = V(E, n, shift(M, w, tuple(A[i]+B[i] for i in range(3))))
        sA, sB = starv(A), starv(B)
        X = prod(sA, W)
        Y = WA
        M01 = Bv(prod(sB, X), WAB)
        M10 = Bv(prod(sA, WB), prod(sB, WA))
        S = sp.expand(M01+M10)
        syms = [tv]
        zs = list(z[:len(E)])
        py = sp.Poly(S, *(zs+syms)) if zs else None
        if py is None:
            vals = [int(x) for x in sp.Poly(S, *syms).coeffs()]
            mn = min(vals)
            reps.append(mn)
        else:
            mn = None
            neg = 0
            for mon, co in py.terms():
                co = sp.expand(co)
                if co == 0:
                    continue
                vals = [int(x) for x in sp.Poly(co, *syms).coeffs()]
                m = min(vals)
                mn = m if mn is None else min(mn, m)
                if m < 0:
                    neg += 1
            reps.append((mn, neg))
    print(name, 'reps', reps, flush=True)
    return reps


def main():
    rng = random.Random(20261127)
    out = {}
    out['single'] = check_case('single', [], 1, 0, rng)
    out['edge'] = check_case('edge', [(0, 1)], 2, 0, rng)
    out['path2'] = check_case('path2', [(0, 1), (1, 2)], 3, 1, rng)
    out['star3'] = check_case('star3', [(0, 1), (0, 2), (0, 3)], 4, 0, rng)
    out['tri'] = check_case('tri', [(0, 1), (1, 2), (0, 2)], 3, 0, rng)
    with open(os.path.join(HERE, 'leaf_test.json'), 'w',
              encoding='utf-8') as f:
        json.dump({k: str(v) for k, v in out.items()}, f,
                  ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()

# -*- coding: utf-8 -*-
"""R2346: corrected component reduction of the off-diagonal leaf lemma.

Two exact statements verified here:
 (I) diagonal-pair bilinear identity (generic 6-vectors X,Y,R):
     B(X(x)R, Y(x)R) = g_R^2 B(X,Y) + g_X g_Y Q(R)
                       + g_R ga_R (g_X ga_Y + g_Y ga_X).
 (II) for a graph G = G1 u G2 with the marked vertex w in G1 and W2 the
     forest sum of G2, the leaf off-diagonal term splits as
     M01+M10(G) = g_{W2}^2 (M01+M10(G1)) + R_+,  R_+ >=_coeff 0,
     where R_+ is the sum of the four correction terms (two Q(W2) terms and
     two gamma terms).  R_+ >= 0 uses Q(W2) >= 0, i.e. the diagonal
     certificate of the strictly smaller graph G2.

Run: python component_reduction2.py
Writes component_reduction2.json
"""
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


def mincoeff(expr, syms):
    expr = sp.expand(expr)
    if expr == 0:
        return 0
    return min(int(x) for x in sp.Poly(expr, *syms).coeffs())


def identity_I():
    """Generic symbolic check of the diagonal-pair bilinear identity."""
    gx, ax, bx, cx, ex, Dx = sp.symbols('gx ax bx cx ex Dx')
    gy, ay, by, cy, ey, Dy = sp.symbols('gy ay by cy ey Dy')
    gr, ar, br, cr, er, Dr = sp.symbols('gr ar br cr er Dr')
    X = (gx, ax, bx, cx, ex, Dx)
    Y = (gy, ay, by, cy, ey, Dy)
    R = (gr, ar, br, cr, er, Dr)
    lhs = Bv(prod(X, R), prod(Y, R))
    rhs = sp.expand(gr**2*Bv(X, Y) + gx*gy*Qv(R)
                    + gr*cr*(gx*cy + gy*cx))
    return sp.expand(lhs-rhs) == 0


def case(rng):
    n1 = rng.randint(1, 4)
    n2 = rng.randint(1, 3)
    # G1: random tree on vertices 0..n1-1 (biases toward connected)
    E1 = []
    if n1 >= 2:
        par = list(range(n1))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        poss = [(i, j) for i in range(n1) for j in range(i+1, n1)]
        rng.shuffle(poss)
        for a, b in poss:
            if f(a) != f(b):
                par[f(a)] = f(b)
                E1.append((a, b))
                if len(E1) == n1-1:
                    break
    # G2: random forest on vertices 0..n2-1 (varying numbers of edges)
    E2 = []
    for i in range(1, n2):
        if rng.random() < 0.6:
            E2.append((rng.randrange(i), i))
    M1 = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n1)]
    M2 = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n2)]
    w = rng.randrange(n1)
    A = tuple(rng.randint(0, 2) for _ in range(3))
    B = tuple(rng.randint(0, 2) for _ in range(3))
    W1 = V(E1, n1, M1)
    W2 = V(E2, n2, M2)
    W = prod(W1, W2)
    sA, sB = star(A), star(B)
    X = prod(sA, W)
    Y1A = V(E1, n1, shift(M1, w, A))
    Y = prod(Y1A, W2)
    WAB = prod(V(E1, n1, shift(M1, w, tuple(A[i]+B[i] for i in range(3)))),
               W2)
    WB = prod(V(E1, n1, shift(M1, w, B)), W2)
    M00 = Bv(prod(sB, X), prod(sB, Y))
    M01 = Bv(prod(sB, X), WAB)          # (starB(x)X, Y^{+B})
    M10 = Bv(prod(sA, WB), prod(sB, Y))  # (X^{+B}, starB(x)Y)
    M11 = Bv(prod(sA, WB), WAB)
    full = sp.expand(M01+M10)
    # component computation on G1 alone
    X1 = prod(sA, W1)
    Y1 = Y1A
    W1AB = V(E1, n1, shift(M1, w, tuple(A[i]+B[i] for i in range(3))))
    W1B = V(E1, n1, shift(M1, w, B))
    cM01 = Bv(prod(sB, X1), W1AB)
    cM10 = Bv(prod(sA, W1B), prod(sB, Y1))
    comp = sp.expand(cM01+cM10)
    gW2 = W2[0]
    rem = sp.expand(full - gW2**2*comp)
    # explicit correction formula
    U1 = prod(sB, X1)          # star(B)(x)star(A)(x)W1
    V1 = W1AB                  # Y1^{+B}
    U2 = prod(sA, W1B)         # X1^{+B}
    V2 = prod(sB, Y1)          # star(B)(x)Y1
    QW2 = Qv(W2)
    corr = sp.expand(
        gW2*W2[3]*(U1[0]*V1[3]+V1[0]*U1[3]+U2[0]*V2[3]+V2[0]*U2[3])
        + QW2*(U1[0]*V1[0]+U2[0]*V2[0]))
    syms = [tv]
    return {
        'n1': n1, 'n2': n2, 'edges1': len(E1), 'edges2': len(E2),
        'rem_min': mincoeff(rem, syms),
        'QW2_min': mincoeff(QW2, syms),
        'identity_corr': sp.expand(rem-corr) == 0,
        'full_min': mincoeff(full, syms),
        'comp_min': mincoeff(comp, syms),
    }


def main():
    rng = random.Random(20261210)
    rep = {'identity_I': identity_I(), 'cases': []}
    print('identity_I', rep['identity_I'], flush=True)
    bad = 0
    for i in range(30):
        r = case(rng)
        rep['cases'].append(r)
        if r['rem_min'] < 0 or not r['identity_corr']:
            bad += 1
            print('BAD', i, r, flush=True)
    rep['n_cases'] = len(rep['cases'])
    rep['n_bad'] = bad
    rep['rem_min_all'] = min(r['rem_min'] for r in rep['cases'])
    rep['QW2_min_all'] = min(r['QW2_min'] for r in rep['cases'])
    print(json.dumps({k: v for k, v in rep.items() if k != 'cases'},
                     ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, 'component_reduction2.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()

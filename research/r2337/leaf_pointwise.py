# -*- coding: utf-8 -*-
"""R2343: symbolic pointwise off-diagonal lemma with a generic environment R.

For arbitrary aggregate R (six generic components), multiplicity vectors
A,B,M, test coefficientwise
  B( starB (x) starA (x) R (x) star(M), R (x) star(M+A+B) )
+ B( starA (x) R (x) star(M+B), starB (x) R (x) star(M+A) ) >= 0.
If true, M01+M10 >= 0 holds termwise for every forest pair."""
import os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
import sys
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402

gR, aR, bR, cR, eR, dR = sp.symbols('gR aR bR cR eR dR')
A0, A1, A2, B0, B1, B2, M0, M1, M2 = sp.symbols(
    'A0 A1 A2 B0 B1 B2 M0 M1 M2')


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


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(x, y)))
                      - Qv(x)-Qv(y))/2)


def main():
    R = (gR, aR, bR, cR, eR, dR)
    sA = star((A0, A1, A2))
    sB = star((B0, B1, B2))
    sM = star((M0, M1, M2))
    sMA = star((M0+A0, M1+A1, M2+A2))
    sMB = star((M0+B0, M1+B1, M2+B2))
    sMAB = star((M0+A0+B0, M1+A1+B1, M2+A2+B2))
    X = prod(sA, prod(R, sM))          # starA (x) R (x) star(M)
    u1 = prod(sB, X)                   # starB (x) starA (x) R (x) star(M)
    Y = prod(R, sMAB)                  # R (x) star(M+A+B) = Y^{+B}
    u2 = prod(sA, prod(R, sMB))        # starA (x) R (x) star(M+B) = X^{+B}
    v1 = prod(sB, prod(R, sMA))        # starB (x) R (x) star(M+A) = starB (x) Y
    v2 = Y
    S = sp.expand(Bv(u1, v2) + Bv(u2, v1))
    syms = [gR, aR, bR, cR, eR, dR,
            A0, A1, A2, B0, B1, B2, M0, M1, M2, tv]
    py = sp.Poly(S, *syms)
    vals = [int(x) for x in py.coeffs()]
    print('terms', len(vals), 'min', min(vals),
          'neg', sum(1 for x in vals if x < 0), flush=True)
    negs = [(mon, v) for mon, v in py.terms() if v < 0]
    print('worst', min(vals), 'first negative monomials', negs[:5],
          flush=True)


if __name__ == '__main__':
    main()

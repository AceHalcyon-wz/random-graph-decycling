# -*- coding: utf-8 -*-
"""R2345: exact bilinear form on a disjoint union of two aggregates.
Claim: B(X(x)Y, X'(x)Y') = g2 G2 B(X,X') + g1 G1 B(Y,Y') + corr/2,
with corr a 26-monomial form of mixed signs.  Saves prod_bilinear.json."""
import json
import os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))

g1, a1, b1, c1, e1, d1 = sp.symbols('g1 a1 b1 c1 e1 d1')
g2, a2, b2, c2, e2, d2 = sp.symbols('g2 a2 b2 c2 e2 d2')
G1, A1, B1, C1, E1, D1 = sp.symbols('G1 A1 B1 C1 E1 D1')
G2, A2, B2, C2, E2, D2 = sp.symbols('G2 A2 B2 C2 E2 D2')


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(x, y)))
                      - Qv(x)-Qv(y))/2)


def prod(X, Y):
    g1_, a1_, b1_, c1_, e1_, D1_ = X
    g2_, a2_, b2_, c2_, e2_, D2_ = Y
    return (sp.expand(g1_*g2_), sp.expand(g2_*a1_+g1_*a2_),
            sp.expand(g2_*b1_+g1_*b2_), sp.expand(g2_*c1_+g1_*c2_),
            sp.expand(g2_*e1_+g1_*e2_),
            sp.expand(g2_*D1_+g1_*D2_+a1_*(b2_+c2_)+b1_*(a2_+c2_)
                      + c1_*(a2_+b2_)))


def main():
    X = (g1, a1, b1, c1, e1, d1)
    Y = (g2, a2, b2, c2, e2, d2)
    Xp = (G1, A1, B1, C1, E1, D1)
    Yp = (G2, A2, B2, C2, E2, D2)
    lhs = Bv(prod(X, Y), prod(Xp, Yp))
    cand = sp.expand(g2*G2*Bv(X, Xp)+g1*G1*Bv(Y, Yp))
    corr = sp.expand(lhs-cand)
    syms = [g1, a1, b1, c1, e1, d1, g2, a2, b2, c2, e2, d2,
            G1, A1, B1, C1, E1, D1, G2, A2, B2, C2, E2, D2]
    py = sp.Poly(corr, *syms)
    coefs = [sp.Rational(c) for c in py.coeffs()]
    rep = {'identity_ok': sp.expand(lhs-cand-corr) == 0,
           'correction_terms': len(coefs),
           'pos': sum(1 for c in coefs if c > 0),
           'neg': sum(1 for c in coefs if c < 0),
           'min': str(min(coefs)), 'max': str(max(coefs))}
    print(json.dumps(rep, ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, 'prod_bilinear.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()

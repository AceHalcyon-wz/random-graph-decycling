# -*- coding: utf-8 -*-
"""R2341: exact star-conjugation identities for the polar form B.

(i)  Q(S (x) X) = g_X^2 Q(S) + g_S^2 Q(X) + 2 g_S g_X ga_S ga_X.
(ii) B(S (x) X, S (x) Y) = g_X g_Y Q(S) + g_S^2 B(X,Y)
                          + g_S ga_S (g_X ga_Y + g_Y ga_X).
(iii) the three-star combination T2+T3 for the leaf induction, single-vertex
      base case."""
import os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
import sys
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import star as star_poly, t as tv   # noqa: E402

gS, alS, beS, gaS, epS = sp.symbols('gS alS beS gaS epS')
x = sp.symbols('gx alx bex gax epx Dx')
y = sp.symbols('gy aly bey gay epy Dy')
A0, A1, A2, B0, B1, B2, N0, N1, N2 = sp.symbols(
    'A0 A1 A2 B0 B1 B2 N0 N1 N2')


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(X, Y):
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(X, Y)))
                      - Qv(X)-Qv(Y))/2)


def six(d):
    return tuple(d) if len(d) == 6 else tuple(d)+(sp.Integer(0),)


def conv(X, Y):
    X, Y = six(X), six(Y)
    g1, a1, b1, c1, e1, D1 = X
    g2, a2, b2, c2, e2, D2 = Y
    return (sp.expand(g1*g2),
            sp.expand(g2*a1+g1*a2),
            sp.expand(g2*b1+g1*b2),
            sp.expand(g2*c1+g1*c2),
            sp.expand(g2*e1+g1*e2),
            sp.expand(g2*D1+g1*D2+a1*(b2+c2)+b1*(a2+c2)+c1*(a2+b2)))


def main():
    S = (gS, alS, beS, gaS, epS, sp.Integer(0))
    X = tuple(x)
    Y = tuple(y)
    # (i)
    lhs = Qv(conv(S, X))
    rhs = sp.expand(x[0]**2*Qv(S)+gS**2*Qv(X)
                    + 2*gS*x[0]*gaS*x[3])
    print('Q-conv identity:', sp.expand(lhs-rhs) == 0, flush=True)
    # (ii)
    lhs = Bv(conv(S, X), conv(S, Y))
    rhs = sp.expand(x[0]*y[0]*Qv(S)+gS**2*Bv(X, Y)
                    + gS*gaS*(x[0]*y[3]+y[0]*x[3]))
    print('B-conv identity:', sp.expand(lhs-rhs) == 0, flush=True)
    # (iii) single-vertex base: T2+T3
    def st(c):
        return star_poly(c)
    A = st((A0, A1, A2))
    Bs = st((B0, B1, B2))
    N = st((N0, N1, N2))
    AS = (A[0], A[1], A[2], A[3], A[4], sp.Integer(0))
    BS = (Bs[0], Bs[1], Bs[2], Bs[3], Bs[4], sp.Integer(0))
    NS = (N[0], N[1], N[2], N[3], N[4], sp.Integer(0))
    X_ = conv(AS, NS)
    Y_ = st((N0+A0, N1+A1, N2+A2))
    Yv = (Y_[0], Y_[1], Y_[2], Y_[3], Y_[4], sp.Integer(0))
    XB = conv(X_, st((B0, B1, B2)))
    YB = st((N0+A0+B0, N1+A1+B1, N2+A2+B2))
    YBv = (YB[0], YB[1], YB[2], YB[3], YB[4], sp.Integer(0))
    T2 = Bv(XB, YBv)
    T3 = Bv(conv(AS, st((N0+B0, N1+B1, N2+B2))),
            conv(BS, Yv))
    Ssum = sp.expand(T2+T3)
    syms = [A0, A1, A2, B0, B1, B2, N0, N1, N2, tv]
    vals = [int(v) for v in sp.Poly(Ssum, *syms).coeffs()]
    print('T2+T3 terms', len(vals), 'min', min(vals),
          'neg', sum(1 for v in vals if v < 0), flush=True)
    print('T2+T3 factor starts:',
          str(sp.factor(Ssum))[:300], flush=True)


if __name__ == '__main__':
    main()

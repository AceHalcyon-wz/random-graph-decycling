# -*- coding: utf-8 -*-
"""R2340: base cross inequality.  For star factors with multiplicity vectors
a,b compute B(star(a) (x) star(b), star(a+b)) (the |U|=1 cross term) and
related quantities; factor and check coefficientwise signs."""
import os
import sympy as sp
from sympy import symbols

HERE = os.path.dirname(os.path.abspath(__file__))
import sys
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import star as star_poly, t as tv   # noqa: E402

a0, a1, a2, b0, b1, b2 = symbols('a0 a1 a2 b0 b1 b2')
a = (a0, a1, a2)
b = (b0, b1, b2)
ab = tuple(a[i]+b[i] for i in range(3))


def six(d):
    return tuple(d) if len(d) == 6 else tuple(d)+(sp.Integer(0),)


def Qv(d):
    g, al, be, ga, ep, D = six(d)
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    x, y = six(x), six(y)
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(x, y)))
                      - Qv(x)-Qv(y))/2)


def agg(facs):
    g, al, be, ga, ep = sp.Integer(1), sp.Integer(0), sp.Integer(0), \
        sp.Integer(0), sp.Integer(0)
    D = sp.Integer(0)
    for (gf, alf, bef, gaf, epf) in facs:
        g, al, be, ga, ep, D = (sp.expand(gf*g),
                                sp.expand(gf*al+alf*g),
                                sp.expand(gf*be+bef*g),
                                sp.expand(gf*ga+gaf*g),
                                sp.expand(gf*ep+epf*g),
                                sp.expand(gf*D+al*(bef+gaf)+be*(alf+gaf)
                                          +ga*(alf+bef)))
    return (g, al, be, ga, ep, D)


def star(c):
    return star_poly(c)


def signstats(poly, syms, tag):
    py = sp.Poly(poly, *syms)
    vals = [int(x) for x in py.coeffs()]
    neg = sum(1 for x in vals if x < 0)
    print(tag, 'terms', len(vals), 'min', min(vals), 'neg', neg, flush=True)
    if neg == 0:
        print('   factor', sp.factor(poly), flush=True)
    return {'terms': len(vals), 'min': min(vals), 'neg': neg}


def main():
    syms = [a0, a1, a2, b0, b1, b2, tv]
    A = star(a)
    B = star(b)
    AB = agg([A, B])
    M = star(ab)
    rep = {}
    rep['B_star_star'] = signstats(Bv(A, B), syms, 'B(star(a),star(b))')
    rep['B_prod_merged'] = signstats(Bv(AB, M), syms, 'B(stara*starb,star(a+b))')
    rep['Q_prod'] = signstats(Qv(AB), syms, 'Q(stara*starb)')
    rep['Q_merged'] = signstats(Qv(M), syms, 'Q(star(a+b))')
    # also B(merged,merged-in-U/e-like) and Euler-type look
    print('B_prod_merged factor:', sp.factor(Bv(AB, M)), flush=True)


if __name__ == '__main__':
    main()

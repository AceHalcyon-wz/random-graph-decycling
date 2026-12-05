# -*- coding: utf-8 -*-
"""The last mile: when a non-terminal edge e has alpha_e = 1 (it belongs to
exactly one of the two forests), adding e to a family MERGES two of its
blocks.  Test whether
    A(merged1, family2) + A(family1, merged2) - LAMBDA * A(family1, family2)
is coefficientwise nonnegative for symbolic block multiplicities.

If true with LAMBDA >= 0, the induction over |U| closes sum_{T_F} A >= 0,
hence MTP_star, hence K, hence the (L) half of P1a.
"""
import json
import os
import sympy as sp
import polar_general as pg
from base_edge_verify import star as star_poly, t as tv

terms = dict(pg.py.terms())
A_gen = sp.expand(terms[(2, 0, 0, 0, 0, 0)])
KEYS = [pg.g1, pg.al1, pg.be1, pg.ga1, pg.ep1, pg.D1,
        pg.g2, pg.al2, pg.be2, pg.ga2, pg.ep2, pg.D2]


def aggregate(facs):
    g, al, be, ga, ep = (sp.Integer(1),)+(sp.Integer(0),)*4
    A = B = C = D = sp.Integer(0)
    for gf, alf, bef, gaf, epf in facs:
        A, B, C, D = (sp.expand(gf*A+g*(bef+gaf)),
                      sp.expand(gf*B+g*(alf+gaf)),
                      sp.expand(gf*C+g*(alf+bef)),
                      sp.expand(gf*D+al*(bef+gaf)+be*(alf+gaf)
                                +ga*(alf+bef)))
        al, be, ga, ep = (sp.expand(gf*al+alf*g), sp.expand(gf*be+bef*g),
                          sp.expand(gf*ga+gaf*g), sp.expand(gf*ep+epf*g))
        g = sp.expand(gf*g)
    return (g, al, be, ga, ep, D)


def A_of(d1, d2):
    return sp.expand(A_gen.subs(dict(zip(KEYS, list(d1)+list(d2)))))


def main():
    a = sp.symbols('a0 a1 a2')
    ap = sp.symbols('ap0 ap1 ap2')
    b = sp.symbols('b0 b1 b2')
    bp = sp.symbols('bp0 bp1 bp2')
    allsyms = list(a)+list(ap)+list(b)+list(bp)+[tv]
    f1 = [star_poly(tuple(a)), star_poly(tuple(ap))]
    f2 = [star_poly(tuple(b)), star_poly(tuple(bp))]
    merged1 = [star_poly(tuple(a[i]+ap[i] for i in range(3)))]
    merged2 = [star_poly(tuple(b[i]+bp[i] for i in range(3)))]
    d1, d2 = aggregate(f1), aggregate(f2)
    m1, m2 = aggregate(merged1), aggregate(merged2)
    A00 = A_of(d1, d2)
    A11 = A_of(m1, d2)
    A12 = A_of(d1, m2)
    rep = {'sympy': sp.__version__}
    for lam in [0, 1, 2]:
        expr = sp.expand(A11+A12-lam*A00)
        if expr == 0:
            rep['lambda_%d' % lam] = {'zero': True}
            continue
        v = [int(x) for x in sp.Poly(expr, *allsyms).coeffs()]
        rep['lambda_%d' % lam] = {'n_terms': len(v), 'min': min(v),
                                  'n_neg': sum(1 for x in v if x < 0)}
        print('lambda', lam, rep['lambda_%d' % lam], flush=True)
    rep['A00_neg'] = sum(1 for x in sp.Poly(A00, *allsyms).coeffs()
                         if int(x) < 0)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'A_merge.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False, indent=1), flush=True)


if __name__ == '__main__':
    main()

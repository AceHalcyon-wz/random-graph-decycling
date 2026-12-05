# -*- coding: utf-8 -*-
"""The LAST MILE: explicit closed form of the z_e^1 cross term when a new
U-edge e merges two blocks.  If this cross term is an explicit sum of
coefficientwise-nonnegative pieces (built from W_f = eps_f(g_f-1) and
g_f gamma_f - eps_f), then induction over |U| proves K(z) >= 0, hence
B_gen >= 0, hence MTP_star, hence K, hence the (L) half of P1a.
"""
import json
import os
import sympy as sp
import polar_general as pg
from base_edge_verify import star as star_poly, t as tv
from A_merge import aggregate

a = sp.symbols('a0 a1 a2')
b = sp.symbols('b0 b1 b2')

terms = dict(pg.py.terms())
A_gen = sp.expand(terms[(2, 0, 0, 0, 0, 0)])
KEYS = [pg.g1, pg.al1, pg.be1, pg.ga1, pg.ep1, pg.D1,
        pg.g2, pg.al2, pg.be2, pg.ga2, pg.ep2, pg.D2]


def K_of(d1, d2):
    """Xi(1,2) = al1*be2 + al1*ga2 + be1*ga2 + ga1*ga2 + g1*ga2
                 - g1*(ep2 + D2)."""
    g1, al1, be1, ga1, ep1, D1 = d1
    g2, al2, be2, ga2, ep2, D2 = d2
    return sp.expand(al1*be2+al1*ga2+be1*ga2+ga1*ga2+g1*ga2
                     -g1*(ep2+D2))


def main():
    # family 1: two separate stars a,b ;  family 2: merged star a+b
    d1 = aggregate([star_poly(tuple(a)), star_poly(tuple(b))])
    d2 = aggregate([star_poly(tuple(a[i]+b[i] for i in range(3)))])
    K12 = K_of(d1, d2)
    K21 = K_of(d2, d1)
    cross = sp.expand(K12+K21)
    allsyms = list(a)+list(b)+[tv]
    py = sp.Poly(cross, *allsyms)
    vals = [int(x) for x in py.coeffs()]
    rep = {'sympy': sp.__version__,
           'cross_n_terms': len(vals), 'cross_min': min(vals),
           'cross_n_neg': sum(1 for x in vals if x < 0),
           'cross_factored': str(sp.factor(cross))[:1500],
           'K12': str(K12)[:500], 'K21': str(K21)[:500]}
    # try to express cross as gamma-like square plus H4 pieces
    ga_a = a[0]*a[2]*tv**2
    ga_b = b[0]*b[2]*tv**2
    g_a = 1+sum(a)*tv
    g_b = 1+sum(b)*tv
    ep_a = a[0]*a[1]*a[2]*tv**3
    ep_b = b[0]*b[1]*b[2]*tv**3
    H = sp.expand((g_a*ga_a-ep_a)*g_b**2+(g_b*ga_b-ep_b)*g_a**2)
    rep['H4_piece'] = str(sp.factor(H))[:600]
    rep['cross_minus_H'] = str(sp.factor(sp.expand(cross-H)))[:800]
    rep['cross_minus_H_min'] = min(int(x) for x in
                                   sp.Poly(sp.expand(cross-H), *allsyms).coeffs())
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'K_merge_cross.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for k, v in rep.items():
        print(k, '=', str(v)[:300], flush=True)


if __name__ == '__main__':
    main()

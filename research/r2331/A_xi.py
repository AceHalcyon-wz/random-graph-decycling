# -*- coding: utf-8 -*-
"""Compute A_Xi = Xi|_{F=empty} directly from the closed-form A coefficient of
the eight-term lemma, for the disjoint-edge mixed term (four stars).

This avoids expanding the 44485-term abstract polynomial: the lemma says the
only remaining certificate is A, and A is a polynomial in the two families'
aggregate data (g,alpha,beta,gamma,eps,A,B,C,D).
"""
import json
import os
import sympy as sp
import polar_general as pg

t = sp.symbols('t')
p = sp.symbols('p0 p1 p2')
q = sp.symbols('q0 q1 q2')
r = sp.symbols('r0 r1 r2')
u = sp.symbols('u0 u1 u2')


def star(P):
    P0, P1, P2 = P
    return (1+(P0+P1+P2)*t, P0*P1*t**2, P1*P2*t**2, P0*P2*t**2,
            P0*P1*P2*t**3)


def addv(*vs):
    return tuple(sum(v[i] for v in vs) for i in range(3))


def agg(facs):
    g, al, be, ga, ep = (sp.Integer(1),)+ (sp.Integer(0),)*4
    A = B = C = D = sp.Integer(0)
    for fac in facs:
        gf, alf, bef, gaf, epf = fac
        A, B, C, D = (sp.expand(gf*A+g*(bef+gaf)),
                      sp.expand(gf*B+g*(alf+gaf)),
                      sp.expand(gf*C+g*(alf+bef)),
                      sp.expand(gf*D+al*(bef+gaf)+be*(alf+gaf)
                                +ga*(alf+bef)))
        al, be, ga, ep = (sp.expand(gf*al+alf*g), sp.expand(gf*be+bef*g),
                          sp.expand(gf*ga+gaf*g), sp.expand(gf*ep+epf*g))
        g = sp.expand(gf*g)
    return {'g': g, 'al': al, 'be': be, 'ga': ga, 'ep': ep,
            'A': A, 'B': B, 'C': C, 'D': D}


# general coefficient A of the eight-term lemma (in pg's symbols)
terms = dict(pg.py.terms())
A_general = sp.expand(terms[(2, 0, 0, 0, 0, 0)])
sub_keys = [pg.g1, pg.al1, pg.be1, pg.ga1, pg.ep1, pg.D1,
            pg.g2, pg.al2, pg.be2, pg.ga2, pg.ep2, pg.D2]


def A_of(f1, f2):
    d1, d2 = agg(f1), agg(f2)
    vals = [d1['g'], d1['al'], d1['be'], d1['ga'], d1['ep'], d1['D'],
            d2['g'], d2['al'], d2['be'], d2['ga'], d2['ep'], d2['D']]
    return sp.expand(A_general.subs(dict(zip(sub_keys, vals))))


mu, nu, ro, si = star(p), star(q), star(r), star(u)
K1 = [mu, nu, ro, si]
K2 = [star(addv(p, q)), star(addv(r, u))]
L1 = [mu, nu, star(addv(r, u))]
L2 = [star(addv(p, q)), ro, si]
AD = sp.expand(A_of(K1, K2)+A_of(L1, L2))
alls = list(p)+list(q)+list(r)+list(u)+[t]
poly = sp.Poly(AD, *alls)
v = [int(x) for x in poly.coeffs()]
rep = {'sympy': sp.__version__,
       'A_disjoint': {'n_terms': len(v), 'min': min(v), 'max': max(v),
                      'n_neg': sum(1 for x in v if x < 0)},
       'Lambda_and_B_minus_Lambda': 'automatically >=0 by eight-term lemma'}

# shared-edge case, for comparison with the 679-term certificate
K1s = [mu, nu, ro]
K2s = [star(addv(p, q, r))]
L1s = [mu, star(addv(q, r))]
L2s = [star(addv(p, q)), ro]
As = sp.expand(A_of(K1s, K2s)+A_of(L1s, L2s))
vs = [int(x) for x in sp.Poly(As, *(list(p)+list(q)+list(r)+[t])).coeffs()]
rep['A_shared'] = {'n_terms': len(vs), 'min': min(vs),
                   'n_neg': sum(1 for x in vs if x < 0)}
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'A_xi.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print(json.dumps(rep, ensure_ascii=False, indent=1), flush=True)

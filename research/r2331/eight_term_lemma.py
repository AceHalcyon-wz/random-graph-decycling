# -*- coding: utf-8 -*-
"""Verify the algebraic eight-term lemma for the factor-convolution semigroup.

For any factor family F built from the abstract aggregates z=(G,a,b,c,w,s):
    G_F = g G, a_F = g a + alpha G, b_F = g b + beta G, c_F = g c + gamma G,
    w_F = g w + eps G, s_F = g s + A a + B b + C c + D G
with the IDENTITIES
    A = beta + gamma, B = alpha + gamma, C = alpha + beta.
Then polar(v_F1, v_F2) = A2 G^2 + B2 G c + L [ab+ac+bc+c^2-G(w+s)] with
    L = 2 g1 g2 >=_coeff 0,
    B2 - L = 2 (g1 gamma2 + g2 gamma1) >=_coeff 0,
and A2 has the explicit formula printed by polar_general.py.
"""
import json
import os
import random
import sympy as sp
import polar_general as pg

from base_edge_verify import (star, factor_of_bundle)


def aggregate(facs):
    """Return (g,alpha,beta,gamma,eps,A,B,C,D) of a factor family applied
    to the abstract aggregates; computed by linear algebra on the 6x6 map."""
    fam = (pg.tG, pg.a, pg.b, pg.c, pg.w, pg.s)
    g, al, be, ga, ep = sp.Integer(1), sp.Integer(0), sp.Integer(0), \
        sp.Integer(0), sp.Integer(0)
    A = B = C = D = sp.Integer(0)
    for fac in facs:
        gf, alf, bef, gaf, epf = fac
        # new s' = gf*s + a*(bef+gaf) + b*(alf+gaf) + c*(alf+bef)
        # with a,b,c already containing G-terms -> D accumulates
        A = sp.expand(gf*A + g*(bef+gaf))
        B = sp.expand(gf*B + g*(alf+gaf))
        C = sp.expand(gf*C + g*(alf+bef))
        D = sp.expand(gf*D + al*(bef+gaf)+be*(alf+gaf)+ga*(alf+bef))
        al = sp.expand(gf*al+alf*g)
        be = sp.expand(gf*be+bef*g)
        ga = sp.expand(gf*ga+gaf*g)
        ep = sp.expand(gf*ep+epf*g)
        g = sp.expand(gf*g)
    return (g, al, be, ga, ep, A, B, C, D)


rep = {'sympy': sp.__version__}
rng = random.Random(20261114)
bad = []
for it in range(120):
    facs = []
    for kind in range(3):
        m = rng.randint(0, 2)
        if m:
            facs.append(factor_of_bundle(kind, m))
    for _ in range(rng.randint(0, 4)):
        facs.append(star(tuple(rng.randint(0, 3) for _ in range(3))))
    g, al, be, ga, ep, A, B, C, D = aggregate(facs)
    if (sp.expand(A-(be+ga)) != 0 or sp.expand(B-(al+ga)) != 0
            or sp.expand(C-(al+be)) != 0):
        bad.append(str(facs))
rep['relation_check'] = {'checked': 120, 'failures': len(bad),
                         'all_three_relations_hold': len(bad) == 0}

# Symbolic substitution of the relations into the general coefficients.
terms = dict(pg.py.terms())
L = sp.expand(terms[(0, 1, 1, 0, 0, 0)])
Bg = sp.expand(terms[(1, 0, 0, 1, 0, 0)])
Ag = sp.expand(terms[(2, 0, 0, 0, 0, 0)])
sub = {pg.A1: pg.be1+pg.ga1, pg.A2: pg.be2+pg.ga2,
       pg.B1: pg.al1+pg.ga1, pg.B2: pg.al2+pg.ga2,
       pg.C1: pg.al1+pg.be1, pg.C2: pg.al2+pg.be2}
BL = sp.expand((Bg-L).subs(sub))
A_red = sp.expand(Ag.subs(sub))
rep['symbolic'] = {
    'Lambda': str(L),
    'B_minus_Lambda': str(sp.factor(BL)),
    'B_minus_Lambda_equals_2_g1gamma2_plus': sp.expand(
        BL-2*(pg.g1*pg.ga2+pg.g2*pg.ga1)) == 0,
    'A_reduced': str(sp.factor(A_red)),
}
# Ga/Gb monomials vanish under the relations
for key in [(1, 1, 0, 0, 0, 0), (1, 0, 1, 0, 0, 0)]:
    rep['symbolic']['vanish_' + str(key)] = sp.expand(
        terms[key].subs(sub)) == 0
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  'eight_term_lemma.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print(json.dumps(rep, ensure_ascii=False, indent=1))

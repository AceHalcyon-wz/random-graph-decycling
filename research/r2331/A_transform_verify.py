# -*- coding: utf-8 -*-
"""Exact verification of the A-coefficient transformation law when both
families get the same extra base factor, with CONCRETE symbolic factor data
(so W_f = eps_f (g_f - 1) holds and the negative abstract term cancels).
"""
import json
import os
import random
import sympy as sp
import polar_general as pg
from base_edge_verify import star as star_poly, factor_of_bundle, t as tv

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
    rng = random.Random(20261122)
    rep = {'checked': 0, 'identity_ok': 0, 'lower_bound_ok': 0,
           'failures': []}
    for it in range(200):
        def mk():
            fs = []
            for k in range(3):
                m = rng.randint(0, 2)
                if m:
                    fs.append(factor_of_bundle(k, m))
            for _ in range(rng.randint(0, 2)):
                fs.append(star_poly(tuple(rng.randint(0, 3)
                                          for _ in range(3))))
            return fs
        f1, f2 = mk(), mk()
        # the SAME extra factor added to both families
        if rng.random() < 0.5:
            f = star_poly(tuple(rng.randint(0, 3) for _ in range(3)))
        else:
            f = factor_of_bundle(rng.randint(0, 2), rng.randint(1, 3))
        d1, d2 = aggregate(f1), aggregate(f2)
        d1n, d2n = aggregate(f1+[f]), aggregate(f2+[f])
        gf, alf, bef, gaf, epf = f
        Aold, Anew = A_of(d1, d2), A_of(d1n, d2n)
        # law: A_new = gf^2 A_old + 2 g1 g2 [(gf*gaf-epf)+gaf^2]
        #                + 2 gf*gaf*(g1*ga2+g2*ga1)
        rhs = sp.expand(gf**2*Aold
                        + 2*d1[0]*d2[0]*((gf*gaf-epf)+gaf**2)
                        + 2*gf*gaf*(d1[0]*d2[3]+d2[0]*d1[3]))
        resid = sp.expand(Anew-rhs)
        extra = sp.expand(2*d1[0]*d2[0]*((gf*gaf-epf)+gaf**2)
                          + 2*gf*gaf*(d1[0]*d2[3]+d2[0]*d1[3]))
        rep['checked'] += 1
        if resid == 0:
            rep['identity_ok'] += 1
        else:
            rep['failures'].append({'it': it, 'residual': str(resid)[:160]})
        if min(int(x) for x in sp.Poly(extra, tv).all_coeffs()) >= 0:
            rep['lower_bound_ok'] += 1
    rep['summary'] = {'checked': rep['checked'],
                      'identity_ok': rep['identity_ok'],
                      'extra_term_coeffwise_nonnegative': rep['lower_bound_ok'],
                      'failures': len(rep['failures'])}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'A_transform_verify.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()

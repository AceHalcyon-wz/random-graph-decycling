# -*- coding: utf-8 -*-
"""Transformation law of the A coefficient when BOTH factor families get the
SAME extra factor (an isolated non-terminal star).  If
    A_new - g_f^2 * A_old >=_coeff 0
then sum_{T_F} A >= 0 is preserved when adding isolated stars, giving the
induction step of MTP_star over the number of non-terminal vertices.
"""
import json
import os
import sympy as sp
import polar_general as pg

gf, alf, bef, gaf, epf = sp.symbols('gf alf bef gaf epf')
terms = dict(pg.py.terms())
A_gen = sp.expand(terms[(2, 0, 0, 0, 0, 0)])

sub = {
    pg.g1: gf*pg.g1,
    pg.g2: gf*pg.g2,
    pg.al1: gf*pg.al1+alf*pg.g1,
    pg.al2: gf*pg.al2+alf*pg.g2,
    pg.be1: gf*pg.be1+bef*pg.g1,
    pg.be2: gf*pg.be2+bef*pg.g2,
    pg.ga1: gf*pg.ga1+gaf*pg.g1,
    pg.ga2: gf*pg.ga2+gaf*pg.g2,
    pg.ep1: gf*pg.ep1+epf*pg.g1,
    pg.ep2: gf*pg.ep2+epf*pg.g2,
    pg.D1: gf*pg.D1+pg.al1*(bef+gaf)+pg.be1*(alf+gaf)+pg.ga1*(alf+bef),
    pg.D2: gf*pg.D2+pg.al2*(bef+gaf)+pg.be2*(alf+gaf)+pg.ga2*(alf+bef),
}
A_new = sp.expand(A_gen.subs(sub, simultaneous=True))
diff = sp.expand(A_new-gf**2*A_gen)
alls = [gf, alf, bef, gaf, epf]+list(pg.S)
py = sp.Poly(diff, *alls)
vals = [int(x) for x in py.coeffs()]
rep = {'sympy': sp.__version__,
       'A_old': str(A_gen),
       'diff_n_terms': len(vals),
       'diff_min': min(vals),
       'diff_max': max(vals),
       'diff_n_neg': sum(1 for x in vals if x < 0),
       'diff_factored': str(sp.factor(diff))[:1200]}
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  'A_transform.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in rep.items() if k != 'A_old'},
                 ensure_ascii=False, indent=1)[:2500])

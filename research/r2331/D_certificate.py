# -*- coding: utf-8 -*-
"""R2331: unconditional certificate for D_{h,g} when h,g share an endpoint.

The mixed term has EXACTLY the same eight-term shape as C_h:
    D = A' G^2 + B' G c + L' [ab+ac+bc+c^2 - G(w+s)]
      = A' G^2 + B' G c + L' c^2 - L' sum_f eps_f P_f^2
   >=_coeff A' G^2 + (B'-L') G c + L' c^2 >=_coeff 0,
using H2--H5 of R2331-A(ii).  The three finite certificates are
    A' >=_coeff 0,  B'-L' >=_coeff 0,  L' >=_coeff 0.
"""
import json
import os
import random
import sympy as sp
import D_hg_probe as m
from base_edge_certificate import (bundle, star, build_F, eps_P2, add, t)

G, a, b, c, w, s = m.G, m.a, m.b, m.c, m.w, m.s
p, q, r = list(m.p), list(m.q), list(m.r)
pq = p+q+r+[t]
d = dict(sp.Poly(m.D, G, a, b, c, w, s).terms())
A = sp.expand(d[(2, 0, 0, 0, 0, 0)])
B = sp.expand(d[(1, 0, 0, 1, 0, 0)])
Wc = sp.expand(d[(1, 0, 0, 0, 1, 0)])
Sc = sp.expand(d[(1, 0, 0, 0, 0, 1)])
L = sp.expand(d[(0, 1, 1, 0, 0, 0)])
BL = sp.expand(B-L)


def profile(expr):
    v = [int(x) for x in sp.Poly(expr, *pq).coeffs()]
    return {'n_terms': len(v), 'min': min(v), 'max': max(v),
            'n_neg': sum(1 for x in v if x < 0)}


rep = {'sympy': sp.__version__, 'eight_term_shape': {
    'Gw_equals_Gs': sp.expand(Wc-Sc) == 0,
    'Gw_equals_minus_L': sp.expand(Wc+L) == 0,
    'ac_equals_L': sp.expand(d[(0, 1, 0, 1, 0, 0)]-L) == 0,
    'bc_equals_L': sp.expand(d[(0, 0, 1, 1, 0, 0)]-L) == 0,
    'c2_equals_L': sp.expand(d[(0, 0, 0, 2, 0, 0)]-L) == 0,
}, 'certificates': {
    'A': profile(A), 'B_minus_L': profile(BL), 'L': profile(L),
}}

TERMS = [(mon, sp.expand(co))
         for mon, co in sp.Poly(m.D, G, a, b, c, w, s).terms() if co != 0]


def evaluate(pv, qv, rv, fam):
    sub = dict(zip(p+q+r, list(pv)+list(qv)+list(rv)))
    out = sp.Integer(0)
    for mon, coeff in TERMS:
        cp = sp.expand(coeff.subs(sub))
        if cp == 0:
            continue
        term = cp
        for v, e in zip(fam, mon):
            if e:
                term *= v**e
        out += term
    return sp.expand(out)


rng = random.Random(20261112)
ok_id = ok_low = 0
bad = []
for it in range(240):
    facs = []
    for kind in range(3):
        mm = rng.randint(0, 2)
        if mm:
            facs.append(bundle(kind, mm))
    for _ in range(rng.randint(0, 2)):
        facs.append(star(tuple(rng.randint(0, 2) for _ in range(3))))
    pv = tuple(rng.randint(0, 3) for _ in range(3))
    qv = tuple(rng.randint(0, 3) for _ in range(3))
    rv = tuple(rng.randint(0, 3) for _ in range(3))
    sub = dict(zip(p+q+r, list(pv)+list(qv)+list(rv)))
    fam, _ = build_F(facs)
    G0, a0, b0, c0, w0, s0 = fam
    eP2 = eps_P2(facs)
    Av, Bv, Lv = (sp.expand(x.subs(sub)) for x in (A, B, L))
    # direct expansion of D from the eight aggregate monomials
    D_direct = evaluate(pv, qv, rv, fam)
    rhs = sp.expand(Av*G0**2+Bv*G0*c0+Lv*c0**2-Lv*eP2)
    if sp.expand(D_direct-rhs) != 0:
        bad.append(('IDENTITY', str(sp.expand(D_direct-rhs))[:120]))
    else:
        ok_id += 1
    low = sp.expand(Av*G0**2+sp.expand(BL.subs(sub))*G0*c0+Lv*c0**2)
    if min(int(x) for x in sp.Poly(low, t).all_coeffs()) < 0:
        bad.append(('LOWER', str(low)[:120]))
    else:
        ok_low += 1
rep['gates'] = {'checked': 240, 'identity_pass': ok_id,
                'lower_bound_pass': ok_low, 'failures': bad[:3]}
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  'D_certificate.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print(json.dumps(rep, ensure_ascii=False, indent=1))

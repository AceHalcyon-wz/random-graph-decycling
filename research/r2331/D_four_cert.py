# -*- coding: utf-8 -*-
"""Check whether the disjoint-edge mixed term has the SAME eight-term shape
as C_h, with A>=0, B-L>=0, L>=0 (all coefficientwise)."""
import json
import os
import sympy as sp
import D_hg_four as m

G, a, b, c, w, s = m.G, m.a, m.b, m.c, m.w, m.s
pq = list(m.p)+list(m.q)+list(m.r)+list(m.u)+[m.t]
d = dict(sp.Poly(m.D, G, a, b, c, w, s).terms())
keys = [(2, 0, 0, 0, 0, 0), (1, 0, 0, 1, 0, 0),
        (1, 0, 0, 0, 1, 0), (1, 0, 0, 0, 0, 1),
        (0, 1, 1, 0, 0, 0), (0, 1, 0, 1, 0, 0),
        (0, 0, 1, 1, 0, 0), (0, 0, 0, 2, 0, 0)]


def prof(expr):
    v = [int(x) for x in sp.Poly(expr, *pq).coeffs()]
    return {'n_terms': len(v), 'min': min(v), 'max': max(v),
            'n_neg': sum(1 for x in v if x < 0)}


A = sp.expand(d.get(keys[0], 0))
B = sp.expand(d.get(keys[1], 0))
Wc = sp.expand(d.get(keys[2], 0))
Sc = sp.expand(d.get(keys[3], 0))
L = sp.expand(d.get(keys[4], 0))
rep = {'sympy': sp.__version__,
       'shape': {
           'Gw_equals_Gs': sp.expand(Wc-Sc) == 0,
           'Gw_equals_minus_L': sp.expand(Wc+L) == 0,
           'ac_equals_L': sp.expand(d.get(keys[5], 0)-L) == 0,
           'bc_equals_L': sp.expand(d.get(keys[6], 0)-L) == 0,
           'c2_equals_L': sp.expand(d.get(keys[7], 0)-L) == 0,
       },
       'certificates': {'A': prof(A), 'B_minus_L': prof(sp.expand(B-L)),
                        'L': prof(L)}}
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  'D_four_cert.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print(json.dumps(rep, ensure_ascii=False, indent=1), flush=True)

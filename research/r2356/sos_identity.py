# -*- coding: utf-8 -*-
"""R2356-A(i): upgrade the R2355-A(i) positive-sum identity to an explicit
SQUARE + positive-sum (SOS-type) certificate on an arbitrary forest F.

SOS identity (denominator-free, proved algebraically):
  det M_F = ( sum_i gamma_i P_i )^2
          + sum_i gamma_i (1 + (a_i + c_i) t) P_i^2,
  P_i = prod_{h != i} g_h,  gamma_i = a_i c_i t^2,
  g_i = 1 + (a_i + b_i + c_i) t.

Derivation: det M_F = g^2 [ sum_i det M_i / g_i^2
             + 2 sum_{i<j} gamma_i gamma_j / (g_i g_j) ]
  and det M_i = gamma_i^2 + gamma_i (1 + (a_i+c_i) t), so
  sum_i det M_i/g_i^2 + 2 sum_{i<j} r_i r_j
    = (sum_i r_i)^2 + sum_i gamma_i(1+(a_i+c_i)t)/g_i^2, r_i=gamma_i/g_i.

This is an INNER-POINT identity (finite t, no top-shell limit, lambda=0):
the object whose determinant is automatically nonnegative is the pair
(X_F, Y_F) with X_F = sum_i gamma_i P_i and Y_F the positive remainder.
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2356_sos_identity.json')
t = sp.symbols('t')
rep = {'sympy': sp.__version__}


def star(P):
    a, b, c = P
    return (1 + (a + b + c) * t, a * b * t**2, b * c * t**2,
            a * c * t**2, a * b * c * t**3)


def base_poly(blocks):
    facs = [star(P) for P in blocks]
    g = sp.expand(sp.prod([f[0] for f in facs]))
    al = sum(f[1] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    be = sum(f[2] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    ga = sum(f[3] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    ep = sum(f[4] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    cross = 0
    for i in range(len(facs)):
        for j in range(i + 1, len(facs)):
            rest = sp.prod([f2[0] for k, f2 in enumerate(facs)
                           if k not in (i, j)])
            fi, fj = facs[i], facs[j]
            cross += (fi[1] * fj[2] + fi[1] * fj[3] + fi[2] * fj[1]
                      + fi[2] * fj[3] + fi[3] * fj[1] + fi[3] * fj[2]) * rest
    e = sp.expand(ep + cross)
    return sp.expand(al + ga), sp.expand(be + ga), g, sp.expand(e - ga)


def direct_det(blocks):
    u, v, g, w = base_poly(blocks)
    return sp.expand(u * v - g * w)


def sos_parts(blocks):
    gs = [1 + (a + b + c) * t for (a, b, c) in blocks]
    k = len(blocks)
    Ps = [sp.expand(sp.prod([gs[h] for h in range(k) if h != i]))
          for i in range(k)]
    X = sp.expand(sum((a * c * t**2) * Ps[i] for i, (a, b, c) in enumerate(blocks)))
    Y = sp.expand(sum((a * c * t**2) * (1 + (a + c) * t) * Ps[i]**2
                      for i, (a, b, c) in enumerate(blocks)))
    return X, Y


def coeff_stats(expr, syms):
    P = sp.Poly(sp.expand(expr), *syms)
    cs = P.coeffs()
    return len(P.terms()), sum(1 for x in cs if x < 0), int(min(cs)) if cs else 0


rows = []
for k in (1, 2, 3):
    blocks = [tuple(sp.symbols('a%d b%d c%d' % (i, i, i))) for i in range(k)]
    syms = [t] + [s for B in blocks for s in B]
    d = direct_det(blocks)
    X, Y = sos_parts(blocks)
    res = sp.expand(d - X**2 - Y)
    nX, nXneg, mX = coeff_stats(X, syms)
    nY, nYneg, mY = coeff_stats(Y, syms)
    rows.append({'mode': 'symbolic', 'k': k,
                 'sos_residual_zero': res == 0,
                 'X_terms': nX, 'X_negative': nXneg, 'X_min': mX,
                 'Y_terms': nY, 'Y_negative': nYneg, 'Y_min': mY,
                 'det_terms': coeff_stats(d, syms)[0]})

for k in (4, 5, 6):
    for seed in range(3):
        blocks = [(1 + (seed + i) % 3, 1 + (2 * seed + i) % 4,
                   1 + (3 * seed + 2 * i) % 3) for i in range(k)]
        d = direct_det(blocks)
        X, Y = sos_parts(blocks)
        res = sp.expand(d - X**2 - Y)
        PX, PY, PD = sp.Poly(X, t), sp.Poly(Y, t), sp.Poly(d, t)
        rows.append({'mode': 'integer', 'k': k, 'seed': seed,
                     'sos_residual_zero': res == 0,
                     'X_negative': sum(1 for x in PX.all_coeffs() if x < 0),
                     'Y_negative': sum(1 for x in PY.all_coeffs() if x < 0),
                     'det_negative': sum(1 for x in PD.all_coeffs() if x < 0),
                     'det_max_degree': PD.degree()})

rep['rows'] = rows
rep['all_sos_residual_zero'] = all(r['sos_residual_zero'] for r in rows)
rep['all_parts_nonneg'] = all(r.get('X_negative', 0) == 0
                              and r.get('Y_negative', 0) == 0 for r in rows)
rep['n_rows'] = len(rows)
rep['all_pass'] = rep['all_sos_residual_zero'] and rep['all_parts_nonneg']

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
for r in rows:
    print('SOS', r['mode'], 'k', r['k'], 'seed', r.get('seed', '-'),
          'res0', r['sos_residual_zero'], 'negX', r.get('X_negative'),
          'negY', r.get('Y_negative'), 'detneg', r.get('det_negative'))
print('all_pass', rep['all_pass'])
print('OUT', OUT)

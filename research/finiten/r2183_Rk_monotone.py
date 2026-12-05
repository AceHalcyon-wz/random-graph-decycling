# -*- coding: utf-8 -*-
"""R2183 follow-up: the object that actually matters for (U) is not pi_k but
    R_k = log(N_k/N_{k+1}) = log((k+1)/(n-k)) + Lambda_k.
If R_k is increasing on k<K, the slope half-side R_k<=beta* (Theta(n) layer
conditions, R2182-A(iii)) collapses to the SINGLE top-layer condition
R_{K-1}<=beta* (R2173-A(iv)).  This script:
  * reads the exhaustive atlas from r2183_ulc_probe.json (no re-enumeration),
  * checks R_k monotonicity exactly (Fraction comparisons of N_k/N_{k+1}),
  * locates every violation (bulk vs top),
  * re-checks real-rootedness with a scale-aware numerical tolerance,
  * computes the ULC=>R-increasing implication rate and the converse failures.

Output: decycling_results/finiten/r2183_Rk_monotone.json
"""
import io
import json
import math
import os
from fractions import Fraction

import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(BASE, 'decycling_results', 'finiten', 'r2183_ulc_probe.json')
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2183_Rk_monotone.json')

data = json.loads(io.open(SRC, encoding='utf-8').read())
rows = data['all_rows']

out_rows = []
r_viol = []
bulk_r_viol = 0
top_r_viol = 0
rr_ok = 0
rr_fail = 0
for r in rows:
    n, K, Ns = r['n'], r['K'], r['Ns']
    # exact ratio N_k/N_{k+1}; R_k = log of that, compare Fractions exactly
    ratios = [Fraction(Ns[k], Ns[k + 1]) for k in range(K)]
    bad = [k + 1 for k in range(K - 1) if ratios[k + 1] < ratios[k]]
    # equivalently: R_{k+1} >= R_k <=> N_{k+1}/N_{k+2} >= N_k/N_{k+1}
    #                              <=> N_{k+1}^2 >= N_k N_{k+2}
    bad2 = [k + 1 for k in range(K - 1) if Ns[k + 1] ** 2 < Ns[k] * Ns[k + 2]]
    assert bad == bad2
    if bad:
        r_viol.append(r)
        bulk_r_viol += sum(1 for k in bad if k < K / 2)
        top_r_viol += sum(1 for k in bad if k >= K / 2)
    # scale-aware real-rootedness recheck
    coeffs = Ns[:K + 1][::-1]
    try:
        roots = np.roots(coeffs)
        scale = max(1.0, float(np.max(np.abs(roots))))
        imag = float(np.max(np.abs(roots.imag))) if len(roots) else 0.0
        rr = bool(imag < 1e-4 * scale)
        if rr:
            rr_ok += 1
        else:
            rr_fail += 1
    except Exception:
        rr, imag = None, None
    out_rows.append(dict(tag=r['tag'], n=n, m=r['m'], K=K, Ns=Ns,
                         R_increasing=(len(bad) == 0),
                         R_violation_layers=bad,
                         pi_decreasing=r['pi_decreasing'],
                         ulc_holds=r['ulc_holds'],
                         real_rooted_tol1e4=rr, max_imag=imag))

ex = [r for r in out_rows if r['tag'].endswith('_all')]
n_all_viol = [r for r in ex if not r['R_increasing']]
n_all_pi_viol = [r for r in ex if not r['pi_decreasing']]
# implication rates
impl = dict(
    ulc_implies_R_increasing=sum(1 for r in out_rows if r['ulc_holds'] and r['R_increasing']),
    ulc_but_R_not_increasing=sum(1 for r in out_rows if r['ulc_holds'] and not r['R_increasing']),
    R_increasing_but_ulc_fails=sum(1 for r in out_rows if r['R_increasing'] and not r['ulc_holds']),
    both_fail=sum(1 for r in out_rows if not r['R_increasing'] and not r['ulc_holds']),
)

payload = dict(
    title='R2183 R_k monotonicity on the pseudoforest vertex family',
    definition='R_k = log(N_k/N_{k+1}); increasing <=> N_{k+1}^2 >= N_k N_{k+2}',
    implication='R_k increasing on k<K => slope half-side R_k<=beta* collapses to '
                'the single top-layer condition R_{K-1}<=beta* (R2182-A(iii), R2173-A(iv))',
    summary=dict(graphs=len(out_rows), exhaustive_graphs=len(ex),
                 exhaustive_R_violations=len(n_all_viol),
                 exhaustive_pi_violations=len(n_all_pi_viol),
                 all_R_violations=len(r_viol),
                 bulk_R_violations=bulk_r_viol, top_R_violations=top_r_viol,
                 real_rooted_ok_tol1e4=rr_ok, real_rooted_fail_tol1e4=rr_fail),
    implication_table=impl,
    R_counterexamples=out_rows and [dict(tag=r['tag'], n=r['n'], m=r['m'], K=r['K'],
                                         Ns=r['Ns'], violations=r['R_violation_layers'],
                                         pi_decreasing=r['pi_decreasing'])
                                    for r in out_rows if not r['R_increasing']][:12],
    note='real-rootedness is only a SUFFICIENT condition for ULC (Newton); '
         'its failure does not contradict ULC/R-increasing',
    all_rows=out_rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('graphs=%d exhaustive=%d' % (len(out_rows), len(ex)))
print('exhaustive R_k violations =', len(n_all_viol),
      '| exhaustive pi_k violations =', len(n_all_pi_viol))
print('all R_k violations =', len(r_viol), '| bulk', bulk_r_viol, '| top', top_r_viol)
print('implication table:', impl)
print('real-rooted (tol 1e-4*scale): ok=%d fail=%d' % (rr_ok, rr_fail))
for r in payload['R_counterexamples'][:5]:
    print('  CE', r['tag'], 'n=%d m=%d K=%d Ns=%s viol=%s pi_dec=%s'
          % (r['n'], r['m'], r['K'], r['Ns'], r['violations'], r['pi_decreasing']))
print('JSON ->', OUT)

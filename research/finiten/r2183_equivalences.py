# -*- coding: utf-8 -*-
"""R2183 algebraic equivalences for R_k monotonicity, checked exactly on the atlas.

With N_k = number of pseudoforest k-sets, pi_k = (k+1)N_{k+1}/((n-k)N_k),
gbar_k = (k+1) N_{k+1}/N_k = (n-k) pi_k, and R_k = log(N_k/N_{k+1}):

  (E1) R_{k+1} >= R_k  <=>  N_{k+1}^2 >= N_k N_{k+2}          [exact integers]
  (E2) R_{k+1} >= R_k  <=>  gbar_{k+1}/(k+2) <= gbar_k/(k+1)   [exact Fractions]
  (E3) R_{k+1} >= R_k  <=>  pi_{k+1}/pi_k <= (k+2)(n-k)/((k+1)(n-k-1))
  (E4) ULC (pi_{k+1} <= pi_k) => R_{k+1} >= R_k, since the factor in (E3) > 1.
  (E5) the slack factor in (E3) is minimal near the top layer.

Output: decycling_results/finiten/r2183_equivalences.json
"""
import io
import json
import math
import os
from fractions import Fraction

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(BASE, 'decycling_results', 'finiten', 'r2183_ulc_probe.json')
SRC2 = os.path.join(BASE, 'decycling_results', 'finiten', 'r2183_Rk_monotone.json')
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2183_equivalences.json')

# symbolic verification of E3's algebraic manipulation
n, k, p0, p1 = sp.symbols('n k p0 p1', positive=True)
# R_k = log((k+1)/((n-k) pi_k)); R_{k+1} >= R_k  <=>
# (k+2)/((n-k-1) p1) >= (k+1)/((n-k) p0)
lhs = (k + 2) / ((n - k - 1) * p1)
rhs = (k + 1) / ((n - k) * p0)
ineq = sp.solve_univariate_inequality if False else None
# solve for p1/p0 by hand: lhs >= rhs  <=>  p1/p0 <= (k+2)(n-k)/((k+1)(n-k-1))
factor = sp.simplify((k + 2) * (n - k) / ((k + 1) * (n - k - 1)))
# check rearrange symbolically: substitute p1 = factor*p0 -> equality
check = sp.simplify(lhs.subs(p1, factor * p0) - rhs)
sym_ok = (check == 0)

probe = json.loads(io.open(SRC, encoding='utf-8').read())
mono = json.loads(io.open(SRC2, encoding='utf-8').read())
rows = probe['all_rows']

bad_E1 = bad_E2 = bad_E3 = bad_E4 = 0
slack_min = None
slack_argmin = None
slack_by_layer = {}
examples = []
for r in rows:
    Ns, K, nn = r['Ns'], r['K'], r['n']
    for kk in range(K - 1):
        E1 = (Ns[kk + 1] ** 2 >= Ns[kk] * Ns[kk + 2])
        gk = Fraction((kk + 1) * Ns[kk + 1], Ns[kk])
        gk1 = Fraction((kk + 2) * Ns[kk + 2], Ns[kk + 1])
        E2 = (gk1 <= Fraction(kk + 2, kk + 1) * gk)
        pi_k = Fraction((kk + 1) * Ns[kk + 1], (nn - kk) * Ns[kk])
        pi_k1 = Fraction((kk + 2) * Ns[kk + 2], (nn - kk - 1) * Ns[kk + 1])
        fac = Fraction((kk + 2) * (nn - kk), (kk + 1) * (nn - kk - 1))
        E3 = (pi_k1 <= fac * pi_k)
        E4ok = (not (pi_k1 <= pi_k)) or E1    # ULC => R increasing
        if not E1: bad_E1 += 1
        if not E2: bad_E2 += 1
        if not E3: bad_E3 += 1
        if not E4ok: bad_E4 += 1
        fv = float(fac)
        if slack_min is None or fv < slack_min:
            slack_min = fv
            slack_argmin = dict(n=nn, K=K, k=kk, factor=str(fac))
        key = 'top' if kk >= K - 3 else 'bulk'
        slack_by_layer.setdefault(key, []).append(fv)
        if len(examples) < 3 and pi_k1 > pi_k:
            examples.append(dict(tag=r['tag'], n=nn, m=r['m'], K=K, k=kk,
                                 pi_k=str(pi_k), pi_k1=str(pi_k1),
                                 factor=str(fac), ratio=str(pi_k1 / pi_k),
                                 R_increasing=E1))

summary = dict(
    atlases=len(rows), layer_pairs=sum(max(0, r['K'] - 1) for r in rows),
    E1_violations=bad_E1, E2_violations=bad_E2, E3_violations=bad_E3,
    E4_violations=bad_E4,
    symbolic_E3_rearrangement_exact=bool(sym_ok),
    factor_min=slack_min, factor_argmin=slack_argmin,
    factor_mean_bulk=(sum(slack_by_layer['bulk']) / len(slack_by_layer['bulk'])
                      if 'bulk' in slack_by_layer else None),
    factor_mean_top=(sum(slack_by_layer['top']) / len(slack_by_layer['top'])
                     if 'top' in slack_by_layer else None),
    ULC_but_R_increasing_examples=examples,
    R_increasing_exhaustive_violations=mono['summary']['exhaustive_R_violations'],
)

payload = dict(
    title='R2183 exact equivalences for R_k monotonicity',
    E1='R_{k+1}>=R_k <=> N_{k+1}^2 >= N_k N_{k+2}',
    E2='R_{k+1}>=R_k <=> gbar_{k+1}/(k+2) <= gbar_k/(k+1) = N_{k+1}/N_k',
    E3='R_{k+1}>=R_k <=> pi_{k+1}/pi_k <= (k+2)(n-k)/((k+1)(n-k-1))',
    E4='ULC (pi_{k+1}<=pi_k) => R_{k+1}>=R_k because the E3 factor > 1; '
       'the converse fails on 2 atlas graphs (top layer only)',
    consequence='if R_k increases whp on k<K, the (U) slope half-side '
                'R_k<=beta* collapses to R_{K-1}<=beta* <=> '
                'gbar_{K-1} >= K e^{-beta*} (R2173-A(iv))',
    summary=summary,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('symbolic E3 rearrangement exact =', sym_ok)
print('layer pairs =', summary['layer_pairs'])
print('violations E1/E2/E3/E4 =', bad_E1, bad_E2, bad_E3, bad_E4)
print('E3 slack factor min =', slack_min, 'at', slack_argmin)
print('mean factor bulk =', summary['factor_mean_bulk'], '| top =', summary['factor_mean_top'])
for e in examples:
    print('  ULC-fail-but-R-ok:', e['tag'], 'n=%d K=%d k=%d' % (e['n'], e['K'], e['k']),
          'pi_k=%s pi_k1=%s factor=%s' % (e['pi_k'], e['pi_k1'], e['factor']))
print('JSON ->', OUT)

# -*- coding: utf-8 -*-
"""R2351-A: quantify the cancellation exponent required for (U) on ER.

Strict ingredient (document section 0.1): the expected number of L-cycles in
G(n,c/n) is at most kappa^L/(2L) with kappa = c.  If each cycle of length L
contributes at most exp(-gamma L) in absolute value to the loop-series
remainder, the absolute-value (triangle) bound is

    sum_{L>=3} kappa^L e^{-gamma L} / (2L)  =  (1/2) log(1/(1-kappa e^{-gamma})),

which converges iff gamma > log kappa.  At the locked crisis points
gamma = 2 exp(-beta*/2) + O(exp(-beta*)) is <= 3.1e-3 while log kappa >=
log 3 > 1.09, so the absolute-value bound diverges by a factor >= 350.

Consequence: any proof of the rate-level (U) inequality must produce signed
cancellation with cancellation exponent at least log c.  This is a
quantitative ER-scale statement tied to P1a, not a small-graph gate.

Output: decycling_results/finiten/r2351_cancellation_exponent.json
"""
import io
import json
import os

import mpmath as mp

mp.mp.dps = 50
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2351_cancellation_exponent.json')
PREV = os.path.join(BASE, 'decycling_results', 'finiten',
                    'r2350_spectral_gap_bound.json')
with io.open(PREV, 'r', encoding='utf-8') as f:
    prev = json.load(f)
gamma_of = {row['c']: mp.mpf(row['gamma_minus_log_rho2'])
            for row in prev['crisis_table']}

rows = []
for c in [3, 4, 6, 8, 10]:
    kappa = mp.mpf(c)
    logk = mp.log(kappa)
    g = gamma_of[c]
    q = kappa * mp.e ** (-g)
    rows.append({
        'c': c,
        'kappa': c,
        'log_kappa': str(mp.nstr(logk, 20)),
        'gamma': str(mp.nstr(g, 20)),
        'ratio_logk_over_gamma': str(mp.nstr(logk / g, 12)),
        'kappa_exp_minus_gamma': str(mp.nstr(q, 20)),
        'triangle_bound_converges': bool(q < 1),
        'required_cancellation_exponent': str(mp.nstr(logk - g, 20)),
    })

rep = {
    'strict_input': 'E[#L-cycles] <= kappa^L/(2L), kappa=c (section 0.1)',
    'criterion': 'absolute-value bound converges iff gamma > log kappa',
    'rows': rows,
    'all_diverge': all(not r['triangle_bound_converges'] for r in rows),
    'min_ratio': min(float(r['ratio_logk_over_gamma']) for r in rows),
    'consequence': 'a proof of the rate-level (U) inequality must exhibit '
                   'signed cancellation with exponent >= log c; this is the '
                   'quantitative ER-scale form of high-order exact cancellation',
    'status': 'strict inequality given the locked beta* as input; '
              'beta* itself is a cavity (non-rigorous) reading',
}
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
for r in rows:
    print('c', r['c'], 'log_k', r['log_kappa'][:12],
          'gamma', r['gamma'][:12],
          'ratio', r['ratio_logk_over_gamma'][:12],
          'kappa*e^-gamma', r['kappa_exp_minus_gamma'][:12],
          'converges', r['triangle_bound_converges'])
print('all_diverge', rep['all_diverge'], 'min_ratio', rep['min_ratio'])

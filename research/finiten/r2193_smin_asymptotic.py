# -*- coding: utf-8 -*-
"""R2193 -- asymptotic scan of s_min(G(n,c/n)) by the first-moment threshold.

E[# violators of size s] = C(n,s) C(M_s, s+1) p^{s+1} (1-p)^{M_s-s-1},
M_s = C(s,2), p = c/n.  For fixed s this is Theta(c^{s+1}/n) -> 0, so the
smallest violator grows with n.  Find s_0(c,n) = min{s : log E > 0} for
n up to 1e8 and compare s_0 / log(n) -- this is the shared geometric scale
behind nu = O(n/log n), the LP/dual failure, and the globality of circuits.

Output: decycling_results/finiten/r2193_smin_asymptotic.json
"""
import io
import json
import math
import os

import mpmath as mp

mp.mp.dps = 60
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2193_smin_asymptotic.json')


def logE(n, cval, s):
    m = s * (s - 1) // 2
    k = s + 1
    if k > m:
        return float('-inf')
    p = mp.mpf(cval) / n
    return float(mp.log(mp.binomial(n, s)) + mp.log(mp.binomial(m, k))
                + k * mp.log(p) + (m - k) * mp.log(1 - p))


rows = []
for cval in (1.5, 2, 3, 4, 6, 8, 10):
    for n in (10**3, 10**4, 10**5, 10**6, 10**7, 10**8):
        first = None
        curve = []
        for s in range(4, 81):
            v = logE(n, cval, s)
            if s <= 14:
                curve.append(dict(s=s, logE=round(v, 2)))
            if v > 0 and first is None:
                first = s
                break
        rows.append(dict(c=cval, n=n, log10_n=round(math.log10(n), 1),
                         s0=first,
                         s0_over_logn=(first / math.log(n)) if first else None,
                         s0_over_log_kappa_n=(first * math.log(cval - 1) / math.log(n))
                         if (first and cval > 2) else None,
                         curve=curve))

payload = dict(
    title='R2193 first-moment threshold for the smallest vertex-circuit',
    formula='log E[# violators of size s] = log C(n,s) + log C(C(s,2),s+1) '
            '+ (s+1) log(c/n) + rest',
    claim='s_0(c,n) grows like log n / log (c-1); hence n/s_0 = Theta(n/log n)',
    summary=dict(points=len(rows), c_values=[1.5, 2, 3, 4, 6, 8, 10],
                 n_range=[1e3, 1e8]),
    rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
for cval in (3, 4, 6, 8, 10):
    line = [r for r in rows if r['c'] == cval]
    print('c=%4s: ' % cval + ' | '.join('n=1e%d s0=%s s0/logn=%.3f'
          % (r['log10_n'], r['s0'], r['s0_over_logn'] or 0) for r in line))
print('JSON ->', OUT)

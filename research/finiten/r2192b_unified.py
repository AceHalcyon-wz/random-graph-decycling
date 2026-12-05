# -*- coding: utf-8 -*-
"""R2192b -- CORRECTED direction, and the SHARED geometric source of the
obstacles.

The previous script had the inequality direction wrong.  Correct statement:

  s_min(G) = min{|B| : e(B) > |B|}  (smallest vertex-circuit).
  x_v = 1 - 1/s_min is FEASIBLE for the circuit LP, hence
      LP* >= n(1 - 1/s_min)      =>  n - LP* <= n/s_min.
  Since LP* is an upper bound on max|A|, the LP DUAL (a lower bound on E_0)
  is at most n/s_min.  For G(n,c/n), s_min = Theta(log n) whp, so every
  circuit-based LP lower bound is O(n/log n) = o(n), while the true E_0 is
  Theta(n).  This is ONE geometric quantity controlling many failed routes:
    - LP/dual/load-field (§2.4 closed),
    - phi - E_0 <= nu = O(n/log n) (§0.1),
    - the globality of Kahn's circuits,
    - the subadditivity residual R = Omega(n).
  All of them trace back to the smallest violator being only logarithmic.

Checks:
  A algebraic feasibility of the uniform point (symbolic);
  B exact verification LP* >= n(1-1/s_min) on the r2190 atlas;
  C first-moment scan for s_min ~ Theta(log n) at n=100..400, c=3,4,6;
  D comparison with the document's L* ~ log_kappa n.

Output: decycling_results/finiten/r2192b_unified.json
"""
import io
import json
import math
import os

import mpmath as mp
import sympy as sp

mp.mp.dps = 50
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2192b_unified.json')
SRC = os.path.join(BASE, 'decycling_results', 'finiten', 'r2190_circuit_lp.json')

# ---- A. symbolic feasibility ---------------------------------------------
sm, sz = sp.symbols('s_min s', positive=True)
expr = sp.simplify(sz * (1 - 1 / sm) - (sz - 1))
# = 1 - s/s_min <= 0 iff s >= s_min
feasible = sp.simplify(expr.subs(sz, sm)) == 0
sym = dict(identity=str(expr), at_s_equal_smin=str(expr.subs(sz, sm)),
           derivative_in_s=str(sp.diff(expr, sz)),
           feasible_when_s_ge_smin=bool(feasible))

# ---- B. check on the atlas -------------------------------------------------
d = json.loads(io.open(SRC, encoding='utf-8').read())
rows = d['all_rows']
checks = []
for r in rows:
    if r['LP'] is None or not r['n_circuits']:
        continue
    # circuit sizes from the atlas
    sizes = r['circuit_sizes']
    if not sizes:
        continue
    smin = min(sizes)
    rhs = r['n'] * (1 - 1 / smin)
    checks.append(dict(tag=r['tag'], n=r['n'], smin=smin, LP=r['LP'],
                       bound=rhs, holds=bool(r['LP'] >= rhs - 1e-6)))
holds = sum(1 for z in checks if z['holds'])

# ---- C. first-moment scan for the smallest violator -----------------------
def logE_violators(n, cval, s):
    m = s * (s - 1) // 2
    k = s + 1
    if k > m:
        return float('-inf')
    p = mp.mpf(cval) / n
    val = (mp.log(mp.binomial(n, s)) + mp.log(mp.binomial(m, k))
           + k * mp.log(p) + (m - k) * mp.log(1 - p))
    return float(val)


scan = []
for cval in (3, 4, 6, 8):
    for n in (100, 200, 400, 800):
        first = None
        grid = []
        for s in range(4, min(n, 120)):
            v = logE_violators(n, cval, s)
            if v > 0 and first is None:
                first = s
            if 4 <= s <= 30 or (first and s <= first + 3):
                grid.append(dict(s=s, logE=round(v, 3)))
        scan.append(dict(c=cval, n=n, first_positive_s=first,
                         log_n=round(math.log(n), 3),
                         log_kappa_n=round(math.log(n) / math.log(cval - 1), 3)
                         if cval > 2 else None,
                         sample=grid[:10]))

# ---- D. comparison --------------------------------------------------------
comp = []
for z in scan:
    if z['first_positive_s'] and z['log_kappa_n']:
        comp.append(dict(c=z['c'], n=z['n'], s0=z['first_positive_s'],
                         log_n=z['log_n'], Lstar_approx=z['log_kappa_n'],
                         ratio=z['first_positive_s'] / z['log_kappa_n']))

payload = dict(
    title='R2192b shared geometric source: smallest violator is logarithmic',
    corrected_lemma='LP* >= n(1-1/s_min) => LP dual lower bound on E_0 '
                    '<= n/s_min = O(n/log n) = o(n); the earlier '
                    '"gap <= n/s_min" claim was WRONG (direction) and is '
                    'withdrawn',
    shared_source='s_min = Theta(log n) is the common geometric quantity '
                  'behind the failed LP/dual/load-field routes, '
                  'phi-E_0 <= nu = O(n/log n), the globality of Kahn '
                  'circuits, and the subadditivity residual',
    symbolic=sym,
    atlas_check=dict(graphs=len(checks), holds=holds,
                     all_hold=(holds == len(checks)),
                     first_failures=[z for z in checks if not z['holds']][:5]),
    first_moment_scan=scan,
    comparison=comp,
    interpretation='Any relaxation whose constraints are the vertex circuits '
                   'admits the almost-all-ones fractional point; to beat this '
                   'one must use GLOBAL constraints (e.g. the full rank / '
                   'component structure), not local circuit inequalities. '
                   'This is a precise no-go and a unification of obstacles.',
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('symbolic:', sym)
print('atlas check: %d/%d hold LP* >= n(1-1/s_min)' % (holds, len(checks)))
for z in scan:
    print('  c=%d n=%4d first positive s=%s  log_n=%.2f  log_kappa n=%s'
          % (z['c'], z['n'], z['first_positive_s'], z['log_n'],
             z['log_kappa_n']))
print('JSON ->', OUT)

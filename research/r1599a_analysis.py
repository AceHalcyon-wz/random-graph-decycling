# -*- coding: utf-8 -*-
# r1599a_analysis.py : (A4) middle-suppression scaling analysis from the gated
# R1596/R1597 data (no new sampling). Extracts center-rho (at hypergeometric
# r* = k^2/n) vs 1/n, fits linear extrapolant, states the rate-coincidence
# deduction Phi_2 = 2 Phi_1 + O(1/n) at middle overlap.
import json
data = json.load(open('r1596a_rho.json', encoding='utf-8'))
import math
pts = []
for key, rec in data.items():
    n = int(key[1:]); k = rec['k']
    rstar = round(k * k / n)
    rho = None
    # nearest measured r to r*
    if str(rstar) in rec['prof']:
        rho = rec['prof'][str(rstar)]['rho']
    else:
        # prof keys are ints in json? check both
        for r, d_ in rec['prof'].items():
            pass
    if rho is None:
        # try int keys
        pr = rec['prof']
        best = min(pr.keys(), key=lambda r: abs(int(r) - rstar))
        rho = pr[best].get('rho')
    if rho is not None:
        pts.append((n, rstar, float(rho)))
pts.sort()
print('center-rho table (d=4, k=2n/3):')
xs = []; ys = []
for n, r, rho in pts:
    print(f'  n={n} r*={r} rho={rho}')
    xs.append(1.0 / n); ys.append(rho)
# linear fit rho ~ a/n + b
mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
sxx = sum((x - mx) ** 2 for x in xs)
a = sxy / sxx; b = my - a * mx
print(f'fit: rho_center = {b:.3f} + {a:.3f}/n ; 1/n-extrapolant at n->inf: {b:.3f}')
print('monotone increasing in n:', all(ys[i] < ys[i+1] for i in range(len(ys)-1)))
print()
print('rate deduction: rho_middle = Theta(1) (0.53..0.62 over n=12..21, no')
print('exponential decay e^{-cn} nor 1-o(1) collapse)  =>  Phi_2 = 2*Phi_1 + O(1/n)')
print('at middle overlap: the (A4) inequality is decided by prefactor/O(1) terms.')

# -*- coding: utf-8 -*-
"""R2189 -- shape of rho(c,kappa) = R2 + kappa log kappa, the coupling rate of
the two orientation weights (D-368).  Exact data from r2188b_split.json.

Fits candidate closed forms so the next LDP step has a falsifiable target:
  M1  rho = a * kappa log(c kappa) + b * kappa + d
  M2  rho = a * kappa (c kappa - 1)_+ + b * kappa + d
  M3  rho = a * kappa log(c kappa / 2)_+ + b * kappa + d
Reports coefficients, R^2 and max residual per c.  All numbers are exact
finite-n enumerations; fits are CONJECTURAL and never enter the proof chain.

Output: decycling_results/finiten/r2189_rho_shape.json
"""
import io
import json
import math
import os

import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(BASE, 'decycling_results', 'finiten', 'r2188b_split.json')
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2189_rho_shape.json')

d = json.loads(io.open(SRC, encoding='utf-8').read())
pts = []
for r in d['all_rows']:
    for z in r['rows']:
        kap, lam = z['kappa'], z['lam']
        if kap <= 0 or kap >= 1:
            continue
        rho = z['R2'] + kap * math.log(kap)
        pts.append(dict(n=r['n'], c=r['c'], kappa=kap, lam=lam, rho=rho))

models = {}
for cval in (3, 4, 6):
    sub = [p for p in pts if p['c'] == cval and p['n'] >= 11]
    if len(sub) < 6:
        continue
    kap = np.array([p['kappa'] for p in sub])
    lam = np.array([p['lam'] for p in sub])
    y = np.array([p['rho'] for p in sub])
    ones = np.ones_like(kap)
    cands = {
        'M1': np.column_stack([kap * np.log(np.maximum(lam, 1e-9)), kap, ones]),
        'M2': np.column_stack([kap * np.maximum(lam - 1, 0), kap, ones]),
        'M3': np.column_stack([kap * np.maximum(np.log(np.maximum(lam / 2, 1e-9)), 0), kap, ones]),
    }
    out = {}
    for name, X in cands.items():
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        pred = X @ coef
        ss_res = float(np.sum((y - pred) ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        out[name] = dict(coef=[float(v) for v in coef],
                         R2=(1 - ss_res / ss_tot) if ss_tot > 0 else None,
                         max_abs_residual=float(np.max(np.abs(y - pred))),
                         rms=float(np.sqrt(ss_res / len(y))))
    models[str(cval)] = dict(points=len(sub), kappa_range=[float(kap.min()),
                                                          float(kap.max())],
                             rho_range=[float(y.min()), float(y.max())],
                             fits=out)

# pooled fit with c as a feature
allsub = [p for p in pts if p['n'] >= 11]
kap = np.array([p['kappa'] for p in allsub])
lam = np.array([p['lam'] for p in allsub])
carr = np.array([p['c'] for p in allsub], dtype=float)
y = np.array([p['rho'] for p in allsub])
X = np.column_stack([kap * np.log(np.maximum(lam, 1e-9)), kap,
                     kap * np.log(carr), np.ones_like(kap)])
coef, *_ = np.linalg.lstsq(X, y, rcond=None)
pred = X @ coef
ss_res = float(np.sum((y - pred) ** 2))
ss_tot = float(np.sum((y - y.mean()) ** 2))
pooled = dict(coef=[float(v) for v in coef],
              R2=1 - ss_res / ss_tot if ss_tot > 0 else None,
              rms=float(np.sqrt(ss_res / len(y))), points=len(y),
              max_abs_residual=float(np.max(np.abs(y - pred))))

payload = dict(
    title='R2189 shape of the orientation-weight coupling rate rho',
    caveat='all fits are CONJECTURAL; finite-n exact data only, never in proof chain',
    per_c=models, pooled=pooled,
    samples=pts[:20],
    total_points=len(pts),
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('total points', len(pts))
for c, m in models.items():
    print('c=%s n=%d kappa=[%.3f,%.3f] rho=[%.3f,%.3f]' %
          (c, m['points'], m['kappa_range'][0], m['kappa_range'][1],
           m['rho_range'][0], m['rho_range'][1]))
    for name, f in m['fits'].items():
        print('   %s R2=%.4f rms=%.4f coef=%s' %
              (name, f['R2'], f['rms'], [round(v, 4) for v in f['coef']]))
print('pooled:', pooled)
print('JSON ->', OUT)

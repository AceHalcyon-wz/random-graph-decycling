# -*- coding: utf-8 -*-
# r1620a_anatomy.py : exact per-r layer decomposition of the (A4) ratio,
#   ratio_pf - ratio_e = sum_r w(r) rho_e(r) (rho_u(r) - 1),   w(r)=C(k,r)C(n-k,k-r)/C(n,k),
# using logged MC profiles: pf rho from logs/r1618d_ratio.log (+r1618d2 for n=27),
# edge-channel rho from logs/r1619f_edgechan.log.  Also prints each layer's own accounting
# sum_r w(r)(rho-1) = ratio-1 (identity check) and the per-r structural deficit.
import re, sys, json
from math import comb

W = 'D:/Users/15272/Desktop/AI4MATH/logs/'

def parse_rho(path):
    out = {}
    cur = None
    txt = open(path, encoding='utf-8', errors='replace').read()
    for line in txt.splitlines():
        m = re.match(r'n=(\d+) k=(\d+)', line.strip())
        if m:
            cur = (int(m.group(1)), int(m.group(2))); out[cur] = {}
            continue
        m = re.match(r'\s*rho: (.+)$', line)
        if m and cur:
            for tok in m.group(1).split():
                r, v = tok.split(':'); out[cur][int(r)] = float(v)
            cur = None
    return out

pf = parse_rho(W + 'r1618d_ratio.log')
pf.update(parse_rho(W + 'r1618d2_ratio.log'))
ed = parse_rho(W + 'r1619f_edgechan.log')
print('pf points:', sorted(pf), ' edge points:', sorted(ed))
rows = []
for key in sorted(set(pf) & set(ed)):
    n, k = key
    pfr = pf[key]; edr = ed[key]
    rs = sorted(set(pfr) & set(edr))
    if len(rs) < 3: continue
    w = {r: comb(k, r) * comb(n - k, k - r) / comb(n, k) for r in rs}
    con_pf = {r: w[r] * pfr[r] for r in rs}
    con_ed = {r: w[r] * edr[r] for r in rs}
    R_pf = sum(con_pf.values()); R_ed = sum(con_ed.values())
    d = {r: con_pf[r] - con_ed[r] for r in rs}
    rows.append(dict(n=n, k=k, ratio_pf=R_pf, ratio_e=R_ed, delta=sum(d.values())))
    print('\n== n=%d k=%d : ratio_pf=%.4f  ratio_e=%.4f  net structural = %+.4f (delta_eff=%.4f)'
          % (n, k, R_pf, R_ed, sum(d.values()), 1 - R_pf / R_ed))
    print('   r      w(r)   rho_pf   rho_e   rho_u  con_pf   con_e   deficit')
    for r in rs:
        print('   %2d  %.5f  %7.3f %7.3f %7.3f  %.4f  %.4f  %+.4f'
              % (r, w[r], pfr[r], edr[r], pfr[r] / edr[r], con_pf[r], con_ed[r], d[r]))
print('\n=== lore: delta_eff vs n ===')
for x in rows: print('n=%2d  delta_eff=%.4f' % (x['n'], 1 - x['ratio_pf'] / x['ratio_e']))

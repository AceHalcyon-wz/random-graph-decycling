# -*- coding: utf-8 -*-
"""R2186 follow-up: locate the loss in the R2185-A(ii) sufficient chain.

(VC) is exact per graph:  Var(g)/gbar_k <= 1 + gbar_k/(k+1), with
  Var(g) = (n-k)^2 Var_{mu_k}(pi_add),  gbar_k = (n-k) pi_k,
so (VC) LHS = (n-k) Var(pi_add)/pi_k  exactly -- NO relaxation.

R2185-A(ii) bounds Var(pi_ref(f)) <= (mu^2/e^2) Var(f), which turns (VC) into
the sufficient condition n Var(f) <= C*.  This script measures the resulting
loss factor
  loss_k = [(1-kappa) mu^2 (n Var(f)) / (e^2 pi_k)] / [Var(g)/gbar_k]  >= 1,
and tests whether the DIRECT object n Var(pi_add) is bounded (which is what a
concentration proof should target).

Reads r2186_cstar.json; no re-enumeration.
Output: decycling_results/finiten/r2186_relaxation.json
"""
import io
import json
import math
import os

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(BASE, 'decycling_results', 'finiten', 'r2186_cstar.json')
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2186_relaxation.json')

d = json.loads(io.open(SRC, encoding='utf-8').read())
rows = d['all_rows']

losses = []
direct = []
for r in rows:
    n, cval = r['n'], r['c']
    for z in r['layers']:
        k, gbar, vg, pik, vf = z['k'], z['gbar'], z['var_g'], z['pi_k'], z['var_f']
        if cval is None or pik <= 0 or gbar <= 0 or k >= r['K']:
            continue
        kap = k / n
        mu = cval * kap
        nvar = vf * n
        lip_bound = (1 - kap) * mu**2 * nvar / (math.e**2 * pik)
        vc_lhs = vg / gbar
        loss = lip_bound / vc_lhs if vc_lhs > 0 else float('inf')
        var_piadd = vg / (n - k)**2
        direct.append(dict(tag=r['tag'], n=n, c=cval, k=k, kappa=kap,
                           n_var_piadd=n * var_piadd,
                           VC_lhs=vc_lhs, VC_rhs=z['VC_rhs'],
                           VC_holds=z['VC_holds'],
                           lip_bound=lip_bound, loss_factor=loss))
        losses.append(loss)

er = [z for z in direct if z['tag'].startswith('ER')]
finite = [x for x in losses if math.isfinite(x)]
fss = []
for n in range(8, 15):
    sub = [z for z in er if z['n'] == n]
    if not sub:
        continue
    fss.append(dict(n=n, layers=len(sub),
                    mean_n_var_piadd=sum(z['n_var_piadd'] for z in sub) / len(sub),
                    max_n_var_piadd=max(z['n_var_piadd'] for z in sub),
                    mean_loss=sum(z['loss_factor'] for z in sub) / len(sub),
                    max_loss=max(z['loss_factor'] for z in sub)))

payload = dict(
    title='R2186 relaxation loss and the direct concentration target',
    exact_VC_identity='Var(g)=(n-k)^2 Var(pi_add), gbar_k=(n-k)pi_k, '
                      'so (VC) LHS = (n-k)Var(pi_add)/pi_k (no relaxation)',
    sufficient_chain='Var(pi_ref(f)) <= (mu^2/e^2) Var(f)  ->  n Var(f) <= C*',
    loss_definition='loss_k = [(1-kappa) mu^2 (n Var(f))/(e^2 pi_k)] / [Var(g)/gbar_k]',
    summary=dict(layer_pairs=len(direct),
                 loss_min=min(finite), loss_median=sorted(finite)[len(finite) // 2],
                 loss_max=max(finite),
                 loss_gt_10=sum(1 for x in finite if x > 10),
                 loss_gt_100=sum(1 for x in finite if x > 100),
                 er_layers=len(er),
                 er_VC_holders=sum(1 for z in er if z['VC_holds']),
                 er_all_Cstar_holders=d['summary']['er_all_Cstar_hold'],
                 er_graphs=d['summary']['er']),
    fss_direct=fss,
    interpretation='the R2185 sufficient chain loses a large factor (Lipschitz '
                   'relaxation), so Var(f)=O(1/n) is the WRONG concentration '
                   'target; the correct target is Var_{mu_k}(pi_add)=O(1/n), '
                   'which is exactly (VC) and needs no Lipschitz step',
    direct_rows_sample=[z for z in er[:12]],
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('loss factor: min=%.3f median=%.3f max=%.3f | >10: %d | >100: %d'
      % (payload['summary']['loss_min'], payload['summary']['loss_median'],
         payload['summary']['loss_max'], payload['summary']['loss_gt_10'],
         payload['summary']['loss_gt_100']))
print('ER layers=%d VC holders=%d | graphs with nVar(f)<=C* : %d/%d'
      % (len(er), sum(1 for z in er if z['VC_holds']),
         d['summary']['er_all_Cstar_hold'], d['summary']['er']))
print('direct finite-size scaling:')
for z in fss:
    print('  n=%2d layers=%3d mean nVar(pi_add)=%.5f max=%.5f mean loss=%.2f max=%.2f'
          % (z['n'], z['layers'], z['mean_n_var_piadd'], z['max_n_var_piadd'],
             z['mean_loss'], z['max_loss']))
print('JSON ->', OUT)

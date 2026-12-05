# -*- coding: utf-8 -*-
"""R2194 -- exact chain test on the circuit atlas:

    n - LP*  <=  nu_2(G)  <=  n / s_min(G)

where nu_2 = maximum number of vertex-disjoint minimal violators (circuits).
The right inequality is immediate (each circuit has >= s_min vertices); the
left is the LP-dual/integer-packing comparison.  If the chain holds on the
exact atlas, the "shared source" is quantified: the LP lower bound, the
circuit packing, and the logarithmic scale all coincide up to constants.

Output: decycling_results/finiten/r2194_packing_chain.json
"""
import io
import json
import os

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(BASE, 'decycling_results', 'finiten', 'r2190_circuit_lp.json')
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2194_packing_chain.json')

d = json.loads(io.open(SRC, encoding='utf-8').read())
rows = []
for r in d['all_rows']:
    if r['LP'] is None:
        continue
    n = r['n']
    smin = min(r['circuit_sizes']) if r['circuit_sizes'] else None
    if not smin:
        continue
    dual = n - r['LP']
    pack = r['circuit_packing']
    rhs = n / smin
    rows.append(dict(tag=r['tag'], n=n, c=None, smin=smin,
                     dual=dual, packing=pack, n_over_smin=rhs,
                     left_holds=bool(dual <= pack + 1e-6),
                     right_holds=bool(pack <= rhs + 1e-6),
                     dual_le_rhs=bool(dual <= rhs + 1e-6)))

left = sum(1 for z in rows if z['left_holds'])
right = sum(1 for z in rows if z['right_holds'])
both = sum(1 for z in rows if z['dual_le_rhs'])
payload = dict(
    title='R2194 exact chain n-LP* <= nu_2 <= n/s_min',
    summary=dict(graphs=len(rows), left_holds=left, right_holds=right,
                 dual_le_rhs=both,
                 mean_dual=sum(z['dual'] for z in rows) / len(rows),
                 mean_packing=sum(z['packing'] for z in rows) / len(rows),
                 mean_rhs=sum(z['n_over_smin'] for z in rows) / len(rows)),
    failures_left=[z for z in rows if not z['left_holds']][:8],
    failures_right=[z for z in rows if not z['right_holds']][:8],
    examples=rows[:12],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('graphs', len(rows), '| left holds', left, '| right holds', right,
      '| dual<=n/s_min', both)
print('means dual=%.4f packing=%.4f n/s_min=%.4f'
      % (payload['summary']['mean_dual'], payload['summary']['mean_packing'],
         payload['summary']['mean_rhs']))
print('JSON ->', OUT)

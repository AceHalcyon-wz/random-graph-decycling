# -*- coding: utf-8 -*-
"""R2183: is the pseudoforest VERTEX family ultra-log-concave?

For a hereditary family A (subsets A of V with G[A] pseudoforest), put
  N_k = #{A in A : |A| = k},  p_k = N_k / C(n,k),  pi_k = p_{k+1}/p_k
      = (k+1) N_{k+1} / ((n-k) N_k)          (addable probability, doc 2.2).
ULC (no internal zeros) <=>  p_k^2 >= p_{k-1} p_{k+1}  <=>  pi_k decreasing.

Why it matters (R2182-A(iii)): R_k = log((k+1)/(n-k)) + Lambda_k with
Lambda_k = -log pi_k.  If pi_k is decreasing then Lambda_k and
log((k+1)/(n-k)) are both increasing, hence R_k is increasing on k<K, so the
slope half-side R_k <= beta* (Theta(n) layer conditions) collapses to the SINGLE
top-layer condition R_{K-1} <= beta* (R2173-A(iv)).  The bulk segment of (U)
would then need no cavity (SD') input, only a combinatorial layer inequality.

The family is NOT a matroid on vertices (KILL LIST), so ULC is not covered by
Adiprasito-Huh-Katz.  This script decides it on an exhaustive atlas and hunts
for counterexamples with exact integer arithmetic.

Also probed: real-rootedness of P_G(t) = sum_k N_k t^k (Newton => ULC, only a
sufficient condition), and the layer position of any violation.

Output: decycling_results/finiten/r2183_ulc_probe.json
"""
import io
import itertools
import json
import math
import os
import random
from fractions import Fraction

import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2183_ulc_probe.json')


def adj_masks(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def is_pf(n, adj, A):
    """G[A] pseudoforest iff every connected component has #edges <= #vertices."""
    rem = A
    while rem:
        low = rem & -rem
        comp = low
        frontier = low
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            u = bit.bit_length() - 1
            nb = adj[u] & A & ~comp
            comp |= nb
            frontier |= nb
        ec = 0
        cc = comp
        while cc:
            bit = cc & -cc
            cc ^= bit
            u = bit.bit_length() - 1
            ec += (adj[u] & comp).bit_count()
        if ec // 2 > comp.bit_count():
            return False
        rem &= ~comp
    return True


def analyse(n, edges, tag):
    adj = adj_masks(n, edges)
    Ns = [0] * (n + 1)
    for A in range(1 << n):
        if is_pf(n, adj, A):
            Ns[A.bit_count()] += 1
    K = max(k for k, v in enumerate(Ns) if v > 0)
    ps = [Fraction(Ns[k], math.comb(n, k)) for k in range(K + 1)]
    pis = [ps[k + 1] / ps[k] for k in range(K)]      # exact Fractions
    violations = [k for k in range(1, K) if pis[k] > pis[k - 1]]
    # exact ULC inequality check (redundant but independent of division order)
    ulc_bad = [k for k in range(1, K)
               if ps[k] * ps[k] < ps[k - 1] * ps[k + 1]]
    # real-rootedness of P_G(t) (numerical, declared as such)
    coeffs = Ns[:K + 1][::-1]
    try:
        roots = np.roots(coeffs)
        max_imag = float(np.max(np.abs(roots.imag))) if len(roots) else 0.0
        real_rooted = bool(max_imag < 1e-6 * max(1.0, float(np.max(np.abs(roots)))))
    except Exception:
        max_imag, real_rooted = None, None
    return dict(tag=tag, n=n, m=len(edges), K=K, Ns=Ns[:K + 1],
                pi=[str(p) for p in pis],
                pi_decreasing=(len(violations) == 0),
                ulc_holds=(len(ulc_bad) == 0),
                violation_layers=violations,
                first_violation=violations[0] if violations else None,
                top_fraction=(violations[0] / K) if violations else None,
                real_rooted=real_rooted, max_imag=max_imag)


rows = []
for n in (3, 4, 5, 6):
    all_e = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(all_e)):
        edges = [all_e[i] for i in range(len(all_e)) if (mask >> i) & 1]
        rows.append(analyse(n, edges, 'n%d_all' % n))

random.seed(20261104)
for n, reps, ps in ((7, 300, ['0.15', '0.3', '0.5', '0.7']),
                    (8, 200, ['0.15', '0.3', '0.5']),
                    (9, 100, ['0.15', '0.3', '0.5']),
                    (10, 60, ['0.15', '0.3']),
                    (11, 30, ['0.12', '0.25'])):
    all_e = list(itertools.combinations(range(n), 2))
    for i in range(reps):
        p = float(random.choice(ps))
        edges = [e for e in all_e if random.random() < p]
        rows.append(analyse(n, edges, 'n%d_rand%d' % (n, i)))

n_all = [r for r in rows if r['tag'].endswith('_all')]
viol_all = [r for r in rows if not r['pi_decreasing']]
ulc_bad_all = [r for r in rows if not r['ulc_holds']]
layer_hist = {}
for r in viol_all:
    for k in r['violation_layers']:
        layer_hist[k] = layer_hist.get(k, 0) + 1
rr_bad = [r for r in rows if r['real_rooted'] is False]

# a compact explicit counterexample: smallest n, then smallest m
ce = sorted(viol_all, key=lambda r: (r['n'], r['m'], r['K']))[0] if viol_all else None
# layer position of violations relative to K: how often does a violation occur
# in the bulk (k < K/2) vs near the top (k >= K/2)?
bulk_viols = sum(1 for r in viol_all for k in r['violation_layers'] if k < r['K'] / 2)
top_viols = sum(1 for r in viol_all for k in r['violation_layers'] if k >= r['K'] / 2)

payload = dict(
    title='R2183 ULC / pi_k monotonicity probe on the pseudoforest vertex family',
    definition='p_k=N_k/C(n,k), pi_k=p_{k+1}/p_k; ULC <=> pi_k decreasing',
    implication='if pi_k decreasing then R_k increasing on k<K, so the (U) slope '
                'half-side R_k<=beta* collapses to the single top-layer condition '
                'R_{K-1}<=beta* (R2173-A(iv)); bulk (SD\') input becomes unnecessary',
    summary=dict(graphs=len(rows), exhaustive_graphs=len(n_all),
                 pi_decreasing_violations=len(viol_all),
                 ulc_violations=len(ulc_bad_all),
                 real_rootedness_failures=len(rr_bad),
                 bulk_layer_violations=bulk_viols, top_layer_violations=top_viols,
                 exhaustive_violation_rate=(len([r for r in n_all if not r['pi_decreasing']]) / len(n_all))),
    first_counterexample=ce,
    counterexample_examples=[r for r in viol_all[:8]],
    layer_histogram={str(k): v for k, v in sorted(layer_hist.items())[:40]},
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('graphs =', len(rows), '| exhaustive =', len(n_all))
print('pi_k NOT decreasing on', len(viol_all), '| ULC fails on', len(ulc_bad_all),
      '| real-rootedness fails on', len(rr_bad))
print('exhaustive violation rate =',
      payload['summary']['exhaustive_violation_rate'])
print('bulk vs top violations:', bulk_viols, top_viols)
if ce:
    print('first counterexample: n=%d m=%d K=%d Ns=%s pi=%s violations=%s'
          % (ce['n'], ce['m'], ce['K'], ce['Ns'], ce['pi'], ce['violation_layers']))
print('JSON ->', OUT)

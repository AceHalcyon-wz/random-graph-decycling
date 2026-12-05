# -*- coding: utf-8 -*-
"""R2187f -- the orientation weight REPAIRS N_k log-concavity: exact
second-difference decomposition.

  log W_k = log N_k + log E_{mu_k}[w],
  Delta^2 log W_k = Delta^2 log N_k + Delta^2 log E_{mu_k}[w] <= 0
  (W log-concave).  On the K_{a,b} family N_k FAILS log-concavity at k=4
  (R2184-A: R_5 < R_4), so the orientation-weight entropy must supply a
  strictly negative second difference there.  This script measures the
  compensation exactly and asks whether it is an identity or an inequality.

Output: decycling_results/finiten/r2187f_repair.json
"""
import io
import itertools
import json
import math
import os
import random

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2187f_repair.json')


def pf_weight(adj, A):
    rem, w = A, 1
    while rem:
        low = rem & -rem
        comp, frontier = low, low
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            x = bit.bit_length() - 1
            nb = adj[x] & A & ~comp
            comp |= nb
            frontier |= nb
        ec, cc = 0, comp
        while cc:
            bit = cc & -cc
            cc ^= bit
            x = bit.bit_length() - 1
            ec += (adj[x] & comp).bit_count()
        eC, vC = ec // 2, comp.bit_count()
        if eC > vC:
            return None
        w *= vC if eC == vC - 1 else 2
        rem &= ~comp
    return w


def analyse(n, edges, tag):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    N = [0] * (n + 1)
    W = [0] * (n + 1)
    for S in range(1 << n):
        w = pf_weight(adj, S)
        if w is None:
            continue
        k = S.bit_count()
        N[k] += 1
        W[k] += w
    K = max(k for k in range(n + 1) if N[k] > 0)
    rows = []
    for k in range(1, K):
        if N[k - 1] * N[k] * N[k + 1] == 0 or W[k - 1] * W[k] * W[k + 1] == 0:
            continue
        d2N = math.log(N[k - 1]) + math.log(N[k + 1]) - 2 * math.log(N[k])
        d2W = math.log(W[k - 1]) + math.log(W[k + 1]) - 2 * math.log(W[k])
        E = [W[j] / N[j] for j in (k - 1, k, k + 1)]
        d2E = math.log(E[0]) + math.log(E[2]) - 2 * math.log(E[1])
        rows.append(dict(k=k, N_k=N[k], W_k=str(W[k]), E_w=E[1],
                         d2_logN=d2N, d2_logW=d2W, d2_logE=d2E,
                         identity_residual=abs(d2W - (d2N + d2E)),
                         N_fails=bool(d2N > 1e-12),
                         W_fails=bool(d2W > 1e-12),
                         compensation_negative=bool(d2E < 0)))
    return dict(tag=tag, n=n, m=len(edges), K=K, rows=rows,
                N_failures=sum(1 for r in rows if r['N_fails']),
                W_failures=sum(1 for r in rows if r['W_fails']),
                max_identity_residual=max((r['identity_residual'] for r in rows),
                                          default=0),
                compensations=sum(1 for r in rows if r['N_fails']
                                  and r['compensation_negative']))


rows = []
for n in range(10, 17):
    a = n // 2
    E = [(i, j) for i in range(a) for j in range(a, n)]
    rows.append(analyse(n, E, 'Khalf_n%d' % n))
random.seed(20261104)
for n in (10, 11, 12, 13, 14):
    for cval in (3, 4, 6):
        E = [e for e in itertools.combinations(range(n), 2)
             if random.random() < cval / n]
        rows.append(analyse(n, E, 'ER_n%d_c%d' % (n, cval)))

kb = [r for r in rows if r['tag'].startswith('Khalf')]
er = [r for r in rows if r['tag'].startswith('ER')]
payload = dict(
    title='R2187f orientation weight repairs N_k log-concavity',
    identity='log W_k = log N_k + log E_{mu_k}[w] (exact)',
    summary=dict(graphs=len(rows), bipartite=len(kb), er=len(er),
                 N_failures_kb=sum(r['N_failures'] for r in kb),
                 W_failures_kb=sum(r['W_failures'] for r in kb),
                 compensations_kb=sum(r['compensations'] for r in kb),
                 N_failures_er=sum(r['N_failures'] for r in er),
                 W_failures_er=sum(r['W_failures'] for r in er),
                 max_identity_residual=max(r['max_identity_residual']
                                           for r in rows)),
    by_graph=[dict(tag=r['tag'], n=r['n'], K=r['K'],
                   N_failures=r['N_failures'], W_failures=r['W_failures'],
                   compensations=r['compensations'],
                   violation_layers=[dict(k=x['k'], d2N=x['d2_logN'],
                                          d2E=x['d2_logE'], d2W=x['d2_logW'])
                                     for x in r['rows'] if x['N_fails']][:4])
              for r in kb],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('summary', payload['summary'])
for r in kb:
    print('  %-12s n=%2d K=%2d N_fail=%d W_fail=%d compensated=%d'
          % (r['tag'], r['n'], r['K'], r['N_failures'], r['W_failures'],
             r['compensations']))
print('JSON ->', OUT)

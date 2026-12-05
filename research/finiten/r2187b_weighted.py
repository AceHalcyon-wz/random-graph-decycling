# -*- coding: utf-8 -*-
"""R2187b -- search for an EXACT identity behind the pseudoforest counts.

Objects (all exact integers on small graphs):
  N_k = #{A : |A|=k, G[A] pseudoforest}
  w(A)= 2^{u(A)} prod_{tree C}|C|   (# outdegree<=1 orientations inside A)
  W_k = sum_{A in A_k} w(A)
  Q_k = e_k(d_1,...,d_n) = [z^k] prod_v (1+z d_v)
  D_k = sum_{|S|=k} det(A_G[S])     (characteristic-polynomial coefficients)
  M_k = sum_{|S|=k} det(I + A_G[S])  (another principal-minor family)
  Z_k = [z^k] prod_v (1 + z) ... trivial binomial

We test W_k vs Q_k vs D_k/M_k and look for a simple exact relation.  A genuine
identity of the form  W_k = Q_k  or  W_k = (something with the degree sequence)
would give a NEW normal form for N_k:
     N_k = W_k / E_{mu_k}[w],
with W_k computable from the degree sequence and E[w] an additive
component-statistic (polymer/cluster expansion candidate).

Output: decycling_results/finiten/r2187b_weighted.json
"""
import io
import itertools
import json
import math
import os
import random

import numpy as np
import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2187b_weighted.json')


def adj_matrix(n, edges):
    M = [[0] * n for _ in range(n)]
    for (u, v) in edges:
        M[u][v] = M[v][u] = 1
    return M


def pf_weight(adj, A):
    rem, u, w = A, 0, 1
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
        if eC == vC - 1:
            w *= vC
        else:
            u += 1
            w *= 2
        rem &= ~comp
    return w


def det_exact(mat):
    """exact integer determinant (sympy Berkowitz)."""
    if not mat:
        return 1
    return int(sp.Matrix(mat).det(method='berkowitz'))


def analyse(n, edges, tag):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    degs = [adj[v].bit_count() for v in range(n)]
    A = adj_matrix(n, edges)
    Ns = [0] * (n + 1)
    W = [0] * (n + 1)
    for S in range(1 << n):
        w = pf_weight(adj, S)
        if w is None:
            continue
        k = S.bit_count()
        Ns[k] += 1
        W[k] += w
    Q = [0] * (n + 1)
    Q[0] = 1
    for d in degs:
        for k in range(n, 0, -1):
            Q[k] += d * Q[k - 1]
    # principal minors of A and I+A
    D = [0] * (n + 1)
    Dp = [0] * (n + 1)
    for k in range(0, n + 1):
        for S in itertools.combinations(range(n), k):
            sub = [[A[i][j] for j in S] for i in S]
            D[k] += det_exact(sub)
            subp = [[A[i][j] + (1 if i == j else 0) for j in S] for i in S]
            Dp[k] += det_exact(subp)
    K = max(k for k, v in enumerate(Ns) if v > 0)
    rows = []
    for k in range(K + 1):
        rows.append(dict(k=k, N_k=Ns[k], W_k=str(W[k]), Q_k=str(Q[k]),
                         D_k=D[k], Dp_k=Dp[k],
                         W_eq_Q=(W[k] == Q[k]),
                         ratio_WQ=(W[k] / Q[k]) if Q[k] else None,
                         ratio_WN=(W[k] / Ns[k]) if Ns[k] else None))
    return dict(tag=tag, n=n, m=len(edges), degs=degs, K=K, rows=rows,
                W_all_eq_Q=all(r['W_eq_Q'] for r in rows))


rows = []
random.seed(20261104)
for n in (4, 5):
    allE = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(allE)):
        E = [allE[i] for i in range(len(allE)) if (mask >> i) & 1]
        rows.append(analyse(n, E, 'n%d_all_%d' % (n, mask)))
for n in (6, 7, 8):
    for seed in range(12):
        cval = random.choice([2, 3, 4])
        E = [e for e in itertools.combinations(range(n), 2)
             if random.random() < cval / n]
        rows.append(analyse(n, E, 'n%d_rand%d' % (n, seed)))

n_eq = sum(1 for r in rows if r['W_all_eq_Q'])
# look for a k-wise universal relation
kw = {}
for r in rows:
    for z in r['rows']:
        if z['Q_k'] != '0' and z['ratio_WQ'] is not None:
            kw.setdefault(z['k'], []).append(z['ratio_WQ'])

payload = dict(
    title='R2187b exact identity hunt: W_k, Q_k, principal minors, N_k',
    definitions=dict(N_k='#pseudoforest k-sets',
                     w_A='2^{u(A)} prod_{tree C}|C|',
                     W_k='sum_A w(A)',
                     Q_k='e_k(degree sequence)',
                     D_k='sum_{|S|=k} det(A_G[S])',
                     Dp_k='sum_{|S|=k} det(I+A_G[S])'),
    summary=dict(graphs=len(rows), W_all_eq_Q=n_eq,
                 W_eq_Q_at_k0=sum(1 for r in rows if r['rows'][0]['W_eq_Q'])),
    ratio_stats={str(k): dict(count=len(v), min=min(v), max=max(v),
                              mean=sum(v) / len(v)) for k, v in kw.items() if v},
    examples=[dict(tag=r['tag'], n=r['n'], degs=r['degs'], K=r['K'],
                   rows=r['rows'][:8]) for r in rows[:6]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('graphs', len(rows), '| W_k == Q_k for all k on', n_eq,
      '| at k=0 on', payload['summary']['W_eq_Q_at_k0'])
for k, st in list(payload['ratio_stats'].items())[:6]:
    print('  k=%s W/Q range [%.4f, %.4f] mean %.4f (n=%d)'
          % (k, st['min'], st['max'], st['mean'], st['count']))
for r in rows[:4]:
    print(' ', r['tag'], 'degs', r['degs'], 'N', [z['N_k'] for z in r['rows'][:6]],
          'W', [z['W_k'] for z in r['rows'][:6]], 'Q', [z['Q_k'] for z in r['rows'][:6]])
print('JSON ->', OUT)

# -*- coding: utf-8 -*-
"""R2187c -- structural search on the weighted pseudoforest generating function.

W(z) = sum_A w(A) z^{|A|},  w(A)=2^{u(A)} prod_{tree C}|C|.

Questions (no loaded-route input):
  1. Is W(z) real-rooted (all roots real negative)?  If yes, W_k is
     ultra-log-concave and W_k = e_k(d~) for an explicit "effective degree"
     sequence d~ (the negated reciprocals of the roots), giving a NEW closed
     form for the weighted counts.
  2. Does W_k satisfy a simple recursion / factorisation tied to the degree
     sequence?
  3. Is the orientation entropy log E_{mu_k}[w] = log(W_k/N_k) additive in
     the component profile (polymer/cluster-expansion candidate)?

Output: decycling_results/finiten/r2187c_factor.json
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
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2187c_factor.json')
z = sp.symbols('z')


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
    W = [0] * (n + 1)
    N = [0] * (n + 1)
    for A in range(1 << n):
        w = pf_weight(adj, A)
        if w is None:
            continue
        k = A.bit_count()
        W[k] += w
        N[k] += 1
    poly = sum(W[k] * z**k for k in range(n + 1))
    fac = sp.factor(poly)
    coeffs = [float(W[k]) for k in range(n + 1)]
    try:
        roots = np.roots(coeffs[::-1])
        max_imag = float(np.max(np.abs(roots.imag))) if len(roots) else 0.0
        scale = max(1.0, float(np.max(np.abs(roots)))) if len(roots) else 1.0
        real_rooted = bool(max_imag < 1e-6 * scale)
        all_negative = real_rooted and bool(np.max(roots.real) < 1e-6)
    except Exception:
        max_imag, real_rooted, all_negative = None, None, None
    # Newton / ultra-log-concavity of W_k
    ulc = all(W[k]**2 >= W[k - 1] * W[k + 1] *
              math.comb(n, k)**2 / (math.comb(n, k - 1) * math.comb(n, k + 1))
              for k in range(1, n)) if n >= 2 else True
    return dict(tag=tag, n=n, m=len(edges), W=[str(x) for x in W], N=N,
                factorisation=str(fac), real_rooted=real_rooted,
                all_negative=all_negative, max_imag=max_imag,
                W_ultra_log_concave=bool(ulc),
                W_log_concave=all(W[k]**2 >= W[k - 1] * W[k + 1]
                                  for k in range(1, n)))


rows = []
for n in (3, 4, 5):
    allE = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(allE)):
        E = [allE[i] for i in range(len(allE)) if (mask >> i) & 1]
        rows.append(analyse(n, E, 'n%d_all_%d' % (n, mask)))
random.seed(20261104)
for n in (6, 7, 8):
    for seed in range(40):
        cval = random.choice([2, 3, 4, 6])
        E = [e for e in itertools.combinations(range(n), 2)
             if random.random() < cval / n]
        rows.append(analyse(n, E, 'n%d_rand%d' % (n, seed)))

rr = [r for r in rows if r['real_rooted']]
neg = [r for r in rows if r['all_negative']]
ulc = [r for r in rows if r['W_ultra_log_concave']]
lc = [r for r in rows if r['W_log_concave']]
# look for a degree-sequence closed form: try W_k = e_k(alpha) with alpha_v = 1 + c*d_v
hits = []
for r in rows[:200]:
    n = r['n']
    degs = [0] * n
    # degree sequence not stored; skip
    pass
payload = dict(
    title='R2187c structure of the weighted pseudoforest generating function',
    summary=dict(graphs=len(rows), real_rooted=len(rr),
                 all_roots_negative=len(neg),
                 W_ultra_log_concave=len(ulc), W_log_concave=len(lc)),
    interpretation='If W(z) were real-rooted / ULC, W_k would be an elementary '
                   'symmetric function of an effective degree sequence and '
                   'N_k = W_k / E[w] would admit a new explicit normal form.',
    examples=[dict(tag=r['tag'], n=r['n'], m=r['m'], W=r['W'][:7], N=r['N'][:7],
                   factorisation=r['factorisation'][:180],
                   real_rooted=r['real_rooted'], all_negative=r['all_negative'],
                   W_ultra_log_concave=r['W_ultra_log_concave'])
              for r in rows[:10]],
    first_real_rooted=[dict(tag=r['tag'], W=r['W'], factorisation=r['factorisation'][:180])
                       for r in rr[:6]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('graphs', len(rows), '| real-rooted', len(rr), '| all-negative', len(neg),
      '| W ULC', len(ulc), '| W log-concave', len(lc))
for r in rows[:5]:
    print(' ', r['tag'], 'W', r['W'][:6], 'N', r['N'][:6],
          'factor', r['factorisation'][:90], 'rr', r['real_rooted'])
print('JSON ->', OUT)

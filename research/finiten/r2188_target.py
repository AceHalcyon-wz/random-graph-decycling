# -*- coding: utf-8 -*-
"""R2188 -- a NEW normal form, obtained by splitting the degree-sequence
functional-orientation count Q_k into (image inside A) x (orientation entropy).

Exact objects:
   Q_k = e_k(d_1..d_n) = #[ (S, f): |S|=k, f(v) in N(v) arbitrary ]   (LOCAL)
   W_k = sum_{A pf, |A|=k} w(A) = #[ (A, sigma): sigma INSIDE A ]      (GLOBAL)
   N_k = #{A pf : |A|=k}

Conjecture (local-tree / degree-profile heuristic, to be tested EXACTLY):
   (1/n) log( Q_{kappa n} / W_{kappa n} )  ->  -kappa log kappa,
because for each v in A the chosen out-neighbour falls inside A with
probability ~ kappa, independently to leading exponential order.

If true, then with s(kappa) := (1/n) log( W_{kappa n} / N_{kappa n} )
(the orientation entropy, a SUM OVER COMPONENTS = additive observable),
   (1/n) log N_k = Phi_deg(kappa) + kappa log kappa - s(kappa),
where Phi_deg(kappa) = lim (1/n) log Q_{kappa n} is an EXPLICIT saddle of the
Poisson degree sequence (inf_z [ E log(1+ z d) - kappa log z ]).
Then (L) becomes the single equation Phi_deg + kappa log kappa = s at
kappa = kappa_q, with both sides computable without Bethe/RS input.

This script tests (1/n) log(Q/W) + kappa log kappa -> 0 on exact data,
computes Phi_deg with the CORRECT inf saddle, and reports the residual.

Output: decycling_results/finiten/r2188_target.json
"""
import io
import itertools
import json
import math
import os
import random

import mpmath as mp

mp.mp.dps = 40
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2188_target.json')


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


def analyse(n, edges, tag, cval):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    degs = [adj[v].bit_count() for v in range(n)]
    Q = [0] * (n + 1)
    Q[0] = 1
    for d in degs:
        for k in range(n, 0, -1):
            Q[k] += d * Q[k - 1]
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
    for k in range(1, K + 1):
        if N[k] == 0 or W[k] == 0 or Q[k] == 0:
            continue
        kap = k / n
        A_n = (math.log(Q[k]) - math.log(W[k])) / n
        B_n = (math.log(W[k]) - math.log(N[k])) / n
        target = -kap * math.log(kap) if kap > 0 else 0.0
        rows.append(dict(k=k, kappa=kap, Q=str(Q[k]), W=str(W[k]), N=N[k],
                         A_n=A_n, B_n=B_n, target_minus_kaplogkap=target,
                         residual=A_n - target,
                         logQ_per_n=math.log(Q[k]) / n,
                         logW_per_n=math.log(W[k]) / n,
                         logN_per_n=math.log(N[k]) / n))
    return dict(tag=tag, n=n, m=len(edges), c=cval, K=K, rows=rows)


def phi_deg_inf(cval, kappa, J=90):
    ps = [mp.e**(-cval) * mp.mpf(cval)**j / mp.factorial(j) for j in range(J)]
    def F(t):
        z = mp.e**mp.mpf(t)
        E = sum(p * mp.log(1 + z * j) for j, p in enumerate(ps) if p > 0)
        return E - kappa * t
    # convex in t? E(log(1+e^t d)) is convex in t, so F is convex -> minimise
    a, b = mp.mpf(-12), mp.mpf(12)
    gr = (mp.sqrt(5) - 1) / 2
    x1, x2 = b - gr * (b - a), a + gr * (b - a)
    f1, f2 = F(x1), F(x2)
    for _ in range(200):
        if f1 > f2:
            a, x1, f1 = x1, x2, f2
            x2 = a + gr * (b - a)
            f2 = F(x2)
        else:
            b, x2, f2 = x2, x1, f1
            x1 = b - gr * (b - a)
            f1 = F(x1)
    return float(F((a + b) / 2))


rows = []
random.seed(20261104)
for n in range(8, 14):
    for cval in (3, 4, 6):
        for seed in range(3):
            E = [e for e in itertools.combinations(range(n), 2)
                 if random.random() < cval / n]
            rows.append(analyse(n, E, 'ER_n%d_c%d_s%d' % (n, cval, seed), cval))

# FSS of the residual at fixed kappa, per c
fss = []
for cval in (3, 4, 6):
    for n in range(8, 14):
        vals = []
        for r in rows:
            if r['n'] != n or r['c'] != cval:
                continue
            for z in r['rows']:
                if 0.45 <= z['kappa'] <= 0.55:
                    vals.append(z['residual'])
        if vals:
            fss.append(dict(c=cval, n=n, kappa_window=[0.45, 0.55],
                            count=len(vals),
                            mean_residual=sum(vals) / len(vals),
                            min_residual=min(vals), max_residual=max(vals)))
phi = []
for cval in (3, 4, 6):
    for kap in ('0.3', '0.5', '0.7', '0.8652'):
        k = mp.mpf(kap)
        phi.append(dict(c=cval, kappa=float(k), phi_deg=phi_deg_inf(cval, k)))

payload = dict(
    title='R2188 degree-sequence / orientation-entropy normal form',
    conjecture='(1/n) log(Q_{kappa n}/W_{kappa n}) -> -kappa log kappa',
    normal_form='(1/n) log N_k = Phi_deg(kappa) + kappa log kappa - s(kappa), '
                's(kappa)=(1/n) log(W_k/N_k) additive over components',
    Phi_deg='inf_z [ E_{d~Poisson(c)} log(1+z d) - kappa log z ] (CORRECT inf, '
            'the sup version in R2187 was wrong and is withdrawn)',
    summary=dict(graphs=len(rows), n_range=[8, 13],
                 fss_window=[0.45, 0.55]),
    phi_deg=phi, fss_residual=fss,
    examples=[dict(tag=r['tag'], n=r['n'], c=r['c'], K=r['K'],
                   rows=r['rows'][:8]) for r in rows[:4]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('Phi_deg (inf saddle):')
for p in phi[:8]:
    print('  c=%d kap=%.4f Phi=%.6f' % (p['c'], p['kappa'], p['phi_deg']))
print('residual A_n + kappa log kappa (kappa in [0.45,0.55]):')
for f in fss:
    print('  c=%d n=%2d count=%2d mean=%+.5f range=[%+.5f,%+.5f]'
          % (f['c'], f['n'], f['count'], f['mean_residual'],
             f['min_residual'], f['max_residual']))
print('JSON ->', OUT)

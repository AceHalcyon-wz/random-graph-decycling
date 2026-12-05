# -*- coding: utf-8 -*-
"""R2187 -- NEW STRUCTURE, outside the loaded routes.

Exact double counting identity (no interpolation, no cavity, no Kahn):

  For each A with G[A] a pseudoforest, the number of "outdegree <= 1"
  orientations INSIDE A is
      w(A) = 2^{u(A)} * prod_{tree components C} |C|,
  where u(A) = number of unicyclic components.  (R2.6 / R1681.)

  Let Q_k := e_k(d_1,...,d_n) = [z^k] prod_v (1 + z d_v), the elementary
  symmetric polynomial of the DEGREE SEQUENCE.  Q_k counts pairs
  (S, f) with |S|=k and f: S -> V choosing one incident edge per v in S
  (a "partial functional orientation" with no constraint on the image).

We test the exact identity / relation between Q_k and the weighted count
  W_k := sum_{A in A_k} w(A),
and measure the orientation entropy
  s_n(k) := (1/n) log( Q_k / N_k ).
If s_n converges to a computable rate function s(kappa), then
  (1/n) log N_{kappa n} = Phi_deg(kappa) - s(kappa),
where Phi_deg(kappa) = lim (1/n) log Q_{kappa n} is an EXPLICIT saddle of the
degree sequence.  (L) would then become a single explicit equation
  Phi_deg(kappa_q) = s(kappa_q),
with no Bethe/RS input.  This is a genuinely different normal form.

This script computes all quantities exactly on small graphs and looks for the
shape of s_n; it also computes Phi_deg for Poisson degrees by saddle point.

Output: decycling_results/finiten/r2187_orientation_entropy.json
"""
import io
import itertools
import json
import math
import os
import random
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 40
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2187_orientation_entropy.json')


def masks(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def pf_weight(adj, A):
    """return (ok, log w(A), tau, u, tree_sizes) for G[A]."""
    rem, tau, u, lw = A, 0, 0, 0.0
    sizes = []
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
            return False, 0.0, 0, 0, []
        if eC == vC - 1:
            tau += 1
            sizes.append(vC)
            lw += math.log(vC)
        else:
            u += 1
            lw += math.log(2)
        rem &= ~comp
    return True, lw, tau, u, sizes


def elementary_symmetric(degs, n):
    """Q_k = e_k(d_1..d_n), exact integers via DP."""
    Q = [0] * (n + 1)
    Q[0] = 1
    for d in degs:
        for k in range(n, 0, -1):
            Q[k] += d * Q[k - 1]
    return Q


def analyse(n, edges, tag, cval=None):
    adj = masks(n, edges)
    degs = [adj[v].bit_count() for v in range(n)]
    Q = elementary_symmetric(degs, n)
    Ns = [0] * (n + 1)
    W = [0.0] * (n + 1)        # sum of w(A) (float logs avoided: use logsumexp style)
    logw_sum = [0.0] * (n + 1)
    logw_sq = [0.0] * (n + 1)
    for A in range(1 << n):
        ok, lw, tau, u, sizes = pf_weight(adj, A)
        if not ok:
            continue
        k = A.bit_count()
        Ns[k] += 1
        logw_sum[k] += lw
        logw_sq[k] += lw * lw
    K = max(k for k, v in enumerate(Ns) if v > 0)
    rows = []
    for k in range(1, K + 1):
        if Ns[k] == 0:
            continue
        m1 = logw_sum[k] / Ns[k]
        var = max(0.0, logw_sq[k] / Ns[k] - m1 * m1)
        Qk = Q[k]
        rows.append(dict(k=k, kappa=k / n, N_k=Ns[k], Q_k=str(Qk),
                         logQ=math.log(Qk) if Qk > 0 else None,
                         logN=math.log(Ns[k]),
                         s_n=((math.log(Qk) - math.log(Ns[k])) / n) if Qk > 0 else None,
                         mean_logw=m1, var_logw=var,
                         logQ_minus_meanlogw=((math.log(Qk) - m1) / n)
                         if Qk > 0 else None))
    return dict(tag=tag, n=n, m=len(edges), c=cval, K=K, Ns=Ns[:K + 1],
                degs=degs, Q=Q[:K + 1], layers=rows)


# saddle for Poisson(c) degrees: prod_v (1+ z d_v) -> exp(n E_d log(1+zd));
# coefficient [z^{kappa n}] has rate sup_z [ E log(1+zd) - kappa log z ].
def phi_deg_poisson(cval, kappa, J=80):
    ps = [mp.e**(-cval) * mp.mpf(cval)**j / mp.factorial(j) for j in range(J)]
    def F(z):
        z = mp.mpf(z)
        E = sum(p * mp.log(1 + z * j) for j, p in enumerate(ps))
        return E - kappa * mp.log(z)
    # golden-section on log z in [-8, 8]
    a, b = mp.mpf(-8), mp.mpf(8)
    gr = (mp.sqrt(5) - 1) / 2
    x1, x2 = b - gr * (b - a), a + gr * (b - a)
    f1, f2 = F(mp.e**x1), F(mp.e**x2)
    for _ in range(160):
        if f1 < f2:
            a, x1, f1 = x1, x2, f2
            x2 = a + gr * (b - a)
            f2 = F(mp.e**x2)
        else:
            b, x2, f2 = x2, x1, f1
            x1 = b - gr * (b - a)
            f1 = F(mp.e**x1)
    return float(F(mp.e**((a + b) / 2)))


rows = []
random.seed(20261104)
for n in range(6, 13):
    for cval in (2, 3, 4, 6):
        for seed in range(3):
            E = [e for e in itertools.combinations(range(n), 2)
                 if random.random() < cval / n]
            rows.append(analyse(n, E, 'ER_n%d_c%d_s%d' % (n, cval, seed), cval))

# aggregate s_n at fixed kappa, per (n,c)
agg = {}
for r in rows:
    for z in r['layers']:
        key = (r['n'], r['c'], round(z['kappa'], 2))
        if z['s_n'] is not None:
            agg.setdefault(key, []).append(z['s_n'])
series = []
for (n, cval, kap), vals in sorted(agg.items()):
    series.append(dict(n=n, c=cval, kappa=kap, count=len(vals),
                       mean_s=sum(vals) / len(vals),
                       min_s=min(vals), max_s=max(vals)))

phi = []
for cval in (2, 3, 4, 6):
    for kap in ('0.3', '0.5', '0.7', '0.85'):
        k = mp.mpf(kap)
        phi.append(dict(c=cval, kappa=float(k),
                        phi_deg=phi_deg_poisson(cval, k)))

payload = dict(
    title='R2187 orientation entropy / degree-sequence symmetric function normal form',
    identity='w(A)=2^{u(A)} prod_{tree C}|C| = #outdegree<=1 orientations inside A',
    Q_definition='Q_k = e_k(d_1..d_n) = [z^k] prod_v (1+z d_v), exact integers',
    W_definition='W_k = sum_{A in A_k} w(A)',
    conjecture='s(kappa)=lim (1/n) log(Q_{kappa n}/N_{kappa n}) exists and is '
               'computable from the component-size profile; then '
               '(1/n) log N_k = Phi_deg(kappa) - s(kappa) and (L) becomes '
               'Phi_deg(kappa_q)=s(kappa_q), with no Bethe/RS input',
    saddle='Phi_deg(kappa)=sup_z [ E_{d~Poisson(c)} log(1+z d) - kappa log z ]',
    summary=dict(graphs=len(rows),
                 n_range=[6, 12],
                 kappa_grid=[0.3, 0.5, 0.7, 0.85],
                 identity_check='Q_k counts partial functional orientations '
                                '(image unconstrained); W_k counts orientations '
                                'with image inside A; the two are DIFFERENT '
                                'objects -- this probe tests whether their '
                                'ratio has a usable rate'),
    phi_deg_poisson=phi,
    s_series=series,
    sample_rows=[dict(tag=r['tag'], n=r['n'], c=r['c'], K=r['K'],
                      degs=r['degs'], Ns=r['Ns'],
                      layers=r['layers'][:6]) for r in rows[:6]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('Phi_deg (Poisson saddle):')
for p in phi[:8]:
    print('  c=%d kappa=%.2f Phi=%.6f' % (p['c'], p['kappa'], p['phi_deg']))
print('s_n means at kappa=0.50 and 0.70 by n:')
for kap in (0.5, 0.7):
    line = [(s['n'], round(s['mean_s'], 4)) for s in series
            if abs(s['kappa'] - kap) < 1e-9 and s['c'] == 3]
    print('  kappa=%.2f c=3:' % kap, line)
print('JSON ->', OUT)

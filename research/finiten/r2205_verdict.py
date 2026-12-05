# -*- coding: utf-8 -*-
"""R2205 -- the adversarial verdict demanded by the R2191 review:
does ZCS's Markov step survive, or is it killed by the unconditioned
second-moment obstruction?  EXACT enumeration over all labelled graphs.

Compute, exactly, for every layer k:
    E[N_k], E[N_k^2], and the ratio E[N_k^2]/E[N_k]^2.
If (1/n) log ratio grows with n (Theta(1) positive), then
    (1/n) log E[D_G(R)] = sup_k [2 beta k/n + (1/n) log E[N_k^2]
                          > 2 beta kappa_q + gap,
so the ZCS Markov criterion FAILS.  The equal-size constraint (|A|=|A'|)
does NOT constrain the overlap s=|A cap A'|, which is exactly the
'overlap-spectrum wing' that killed the naive annealed second moment.
We also test the CONDITIONED variable N_k / binom(n,k) (the 'changed
counted variable' of section 9.7) to see whether the ratio becomes bounded.

Output: decycling_results/finiten/r2205_verdict.json
"""
import io
import itertools
import json
import math
import os
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 40
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2205_verdict.json')


def N_sequence(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    N = [0] * (n + 1)
    for A in range(1 << n):
        rem, ok = A, True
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
            if ec // 2 > comp.bit_count():
                ok = False
                break
            rem &= ~comp
        if ok:
            N[A.bit_count()] += 1
    return N


def run(n, cval):
    allE = list(itertools.combinations(range(n), 2))
    m = len(allE)
    p = Fraction(cval, n)
    q = 1 - p
    EN = [Fraction(0)] * (n + 1)
    EN2 = [Fraction(0)] * (n + 1)
    for mask in range(1 << m):
        E = [allE[i] for i in range(m) if (mask >> i) & 1]
        N = N_sequence(n, E)
        prob = p**len(E) * q**(m - len(E))
        for k, Nk in enumerate(N):
            EN[k] += prob * Nk
            EN2[k] += prob * Nk * Nk
    rows = []
    for k in range(n + 1):
        if EN[k] == 0:
            continue
        ratio = float(EN2[k] / (EN[k] ** 2)) if EN[k] else None
        rows.append(dict(k=k, E_Nk=float(EN[k]), E_Nk2=float(EN2[k]),
                         log_ratio_per_n=(math.log(ratio) / n) if ratio and ratio > 0 else None))
    worst = max((r['log_ratio_per_n'] for r in rows
                 if r['log_ratio_per_n'] is not None), default=None)
    # conditioned variable: X_k = N_k / C(n,k); ratio of second to first^2
    cond = []
    for k in range(n + 1):
        if EN[k] == 0:
            continue
        b = math.comb(n, k)
        ex = float(EN[k]) / b
        ex2 = float(EN2[k]) / (b * b)
        cr = ex2 / (ex * ex) if ex > 0 else None
        cond.append(dict(k=k, conditioned_log_ratio_per_n=(math.log(cr) / n)
                         if cr and cr > 0 else None))
    worst_cond = max((z['conditioned_log_ratio_per_n'] for z in cond
                      if z['conditioned_log_ratio_per_n'] is not None), default=None)
    return dict(n=n, c=cval, graphs=1 << m, layers=rows,
                worst_log_ratio_per_n=worst,
                worst_conditioned_log_ratio_per_n=worst_cond)


results = [run(n, cval) for n in (3, 4, 5, 6) for cval in (2, 3, 4)]
payload = dict(
    title='R2205 adversarial verdict on the ZCS Markov step',
    criterion='ZCS needs (1/n) log E[D_G(e^beta*)] <= 2 beta* kappa_q; '
             'E[D]=sum_k R^{2k} E[N_k^2].',
    verdict='if (1/n) log (E[N_k^2]/E[N_k]^2) is positive and Theta(1) in n, '
            'the unconditioned second moment dominates and the ZCS Markov '
            'step FAILS; the equal-size constraint does not restrict overlap',
    summary=dict(cases=len(results),
                 worst_by_n={str(k): [r['worst_log_ratio_per_n'] for r in results
                                     if r['n'] == k] for k in (3, 4, 5, 6)},
                 conditioned_by_n={str(k): [r['worst_conditioned_log_ratio_per_n']
                                           for r in results if r['n'] == k]
                                  for k in (3, 4, 5, 6)}),
    results=results,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)
for n in (3, 4, 5, 6):
    ws = [r['worst_log_ratio_per_n'] for r in results
          if r['n'] == n and r['worst_log_ratio_per_n'] is not None]
    cs = [r['worst_conditioned_log_ratio_per_n'] for r in results
          if r['n'] == n and r['worst_conditioned_log_ratio_per_n'] is not None]
    print('n=%d  worst (1/n)log E[N_k^2]/E[N_k]^2 in [%s] ; conditioned [%s]'
          % (n, ['%.4f' % x for x in ws], ['%.4f' % x for x in cs]))
print('JSON ->', OUT)

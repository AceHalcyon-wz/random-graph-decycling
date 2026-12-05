# -*- coding: utf-8 -*-
"""R2204 -- Phase-Cancelled Replica (PCR): does the complex-circle phase
cancellation suppress atypical graphs?  EXACT enumeration over all labelled
graphs on n<=6 vertices.

ZCS hierarchy (R2203): the power mean M_q = (int|Z(R e^{i th})|^q)^{1/q}
increases in q, so q -> 0 converges to the exact Jensen value I(R), and
log N_K = I(R) - K log R - O(R).  The q->0 limit of the QUENCHED average
  E[ int |Z|^q ]  is the replica-trick object WITH phase cancellation,
different from the standard E[Z(R)^q] (no phase).  If the phase cancellation
suppresses atypical graphs (the ones carrying the annealed gap A(kappa_q)),
then PCR would give a strictly smaller quenched free energy than the
annealed one -- a genuinely new mechanism for (L).

Test: compute exactly (over all G on n vertices, p=c/n)
  REP_q = E[ Z_G(R)^q ],
  PCR_q = E[ (1/M) sum_m |Z_G(R e^{2 pi i m/M})|^q ],
and report Delta_n = (1/n) (log PCR_q - log REP_q) <= 0, plus its n-scaling.

All graph probabilities are exact Fractions; the sums use log-domain mpmath.
Output: decycling_results/finiten/r2204_pcr.json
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
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2204_pcr.json')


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
    K = max(k for k in range(n + 1) if N[k] > 0)
    return N[:K + 1], K


def logsumexp(vals):
    m = max(vals)
    return m + mp.log(sum(mp.e**(v - m) for v in vals))


def run(n, cval, R, q, M=32):
    allE = list(itertools.combinations(range(n), 2))
    m = len(allE)
    p = Fraction(cval, n)
    qp = 1 - p
    logp, logq = mp.log(mp.mpf(p.numerator) / p.denominator), mp.log(mp.mpf(qp.numerator) / qp.denominator)
    terms_rep, terms_pcr = [], []
    for mask in range(1 << m):
        E = [allE[i] for i in range(m) if (mask >> i) & 1]
        N, K = N_sequence(n, E)
        e = len(E)
        if qp == 0:
            if e != m:
                continue
            lw = mp.mpf(0)
        else:
            lw = e * logp + (m - e) * logq
        ZR = mp.mpf(sum(int(N[k]) * mp.mpf(R)**k for k in range(K + 1)))
        terms_rep.append(lw + q * mp.log(ZR))
        acc = mp.mpf(0)
        for j in range(M):
            th = 2 * mp.pi * j / M
            w = mp.mpf(R) * mp.e**(1j * th)
            v = mp.mpc(0)
            for k in range(K, -1, -1):
                v = v * w + N[k]
            acc += abs(v)**mp.mpf(q)
        terms_pcr.append(lw + mp.log(acc / M))
    return dict(n=n, c=cval, R=R, q=q, M=M,
                log_REP=float(logsumexp(terms_rep)),
                log_PCR=float(logsumexp(terms_pcr)),
                Delta=float((logsumexp(terms_pcr) - logsumexp(terms_rep)) / n))


rows = []
for n in (3, 4, 5):
    for cval in (2, 3):
        for q in (0.5, 1.0):
            rows.append(run(n, cval, 2.0, q, M=24))

payload = dict(
    title='R2204 Phase-Cancelled Replica: exact finite-n test',
    question='does the complex-circle phase cancellation suppress atypical '
             'graphs enough to close the annealed gap?',
    summary=dict(cases=len(rows),
                 all_Delta_nonpositive=all(r['Delta'] <= 1e-9 for r in rows),
                 mean_Delta=sum(r['Delta'] for r in rows) / len(rows),
                 Delta_by_n={str(n): [r['Delta'] for r in rows if r['n'] == n]
                             for n in (3, 4, 5)}),
    rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)
print('cases=%d all Delta<=0: %s mean Delta=%.5f'
      % (len(rows), payload['summary']['all_Delta_nonpositive'],
         payload['summary']['mean_Delta']))
for n in (3, 4, 5):
    ds = payload['summary']['Delta_by_n'][str(n)]
    print('  n=%d Delta range [%.5f, %.5f] mean %.5f'
          % (n, min(ds), max(ds), sum(ds) / len(ds)))
for r in rows[:4]:
    print('  n=%d c=%d q=%.1f logREP=%.4f logPCR=%.4f Delta=%.5f'
          % (r['n'], r['c'], r['q'], r['log_REP'], r['log_PCR'], r['Delta']))
print('JSON ->', OUT)

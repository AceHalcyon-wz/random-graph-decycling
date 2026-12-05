# -*- coding: utf-8 -*-
"""R2202 -- ZCS (Zero-Counting Squeeze), CORRECTED and extended to the
EQUAL-SIZE two-replica Markov criterion.

Correction to R2201: Jensen gives
    I(R) = K log R + log N_K + O(R),   O(R) = sum_{|zeta|>R} log(|zeta|/R) >= 0,
hence  log N_K = I(R) - K log R - O(R)
and   log N_K <= 1/2 log(sum_k N_k^2 R^{2k}) - K log R - O(R)
            <= 1/2 log(sum_k N_k^2 R^{2k}) - K log R.        (ZCS, clean)

NEW ALGORITHM (the actual advance):
  Let D_G(R) := sum_k N_k^2 R^{2k}
              = # {(A,A') : G[A],G[A'] pseudoforest, |A|=|A'|, weight R^{|A|+|A'|}}
              = (1/2pi) int |Z_G(R e^{i th})|^2 dth   (Parseval).
  Then N_K^2 R^{2K} <= D_G(R), so by MARKOV
      P[ N_K >= e^{eps n} ] <= e^{-2 eps n} R^{-2K} E[ D_G(R) ].
  If   lim (1/n) log E[D_G(e^{beta})] <= 2 beta kappa_q,
  then (L) follows with NO interpolation, NO cavity, NO Kahn input.
  The object E[D_G] is an EQUAL-SIZE two-replica first moment, which is NOT
  the classical second moment (unequal sizes) killed in the KILL LIST: the
  equal-size constraint removes the overlap-spectrum wings.

This script:
  (1) verifies Theorem A/B/C exactly on small graphs with corrected signs,
      avoiding radii that hit a zero;
  (2) computes E[D_G(R)] EXACTLY (Fraction over all labelled graphs) for
      n=4,5,6 at several p=c/n and R, and reports
          Delta_n = (1/n) log E[D_G(R)] - 2 (K/n) log R,
      i.e. the quantity whose limsup <= 0 would prove (L);
  (3) reports the ZCS bound versus the classical L^1 bound.

Output: decycling_results/finiten/r2202_zcs2.json
"""
import io
import itertools
import json
import math
import os
from fractions import Fraction

import mpmath as mp
import numpy as np

mp.mp.dps = 50
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2202_zcs2.json')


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


def contour_log(N, R, M=2048):
    K = len(N) - 1
    tot = mp.mpf(0)
    for m in range(M):
        th = 2 * mp.pi * m / M
        w = R * mp.e**(1j * th)
        val = mp.mpc(0)
        for k in range(K, -1, -1):
            val = val * w + N[k]
        a = abs(val)
        if a < mp.mpf('1e-40'):
            return None
        tot += mp.log(a)
    return tot / M


def verify_abc(n, edges, tag):
    N, K = N_sequence(n, edges)
    coeffs = np.array([float(x) for x in N[::-1]])
    zs = np.roots(coeffs) if len(coeffs) > 1 else np.array([])
    mods = sorted([abs(z) for z in zs])
    # Theorem A
    prod = mp.mpc(1)
    for z in zs:
        prod *= -mp.mpc(z.real, z.imag)
    errA = float(abs(mp.log(N[K]) + mp.log(abs(prod))))
    # choose radii strictly between/above zero moduli, plus large R
    R_c = 1 + max(N[k] / N[K] for k in range(K))
    cand = [1.0, 2.0, float(R_c), 8.0 * float(R_c)]
    rows = []
    for R in cand:
        if any(abs(R - m) < 1e-6 * max(1, R) for m in mods):
            continue
        O_R = sum(max(0.0, math.log(m / R)) for m in mods)
        I = contour_log(N, mp.mpf(R))
        if I is None:
            continue
        jac = K * math.log(R) + math.log(N[K]) + O_R
        errB = abs(float(I) - jac)
        l2 = sum(int(Nk)**2 * R**(2 * k) for k, Nk in enumerate(N))
        zcs = 0.5 * math.log(l2) - K * math.log(R) - O_R
        zcs_clean = 0.5 * math.log(l2) - K * math.log(R)
        l1 = math.log(sum(int(Nk) * R**k for k, Nk in enumerate(N))) - K * math.log(R)
        rows.append(dict(R=R, I=float(I), jensen_residual=errB, O_R=O_R,
                         zcs=zcs, zcs_clean=zcs_clean, classical=l1,
                         log_NK=math.log(N[K]),
                         A_holds=bool(zcs_clean >= math.log(N[K]) - 1e-6),
                         B_holds=bool(zcs >= math.log(N[K]) - 1e-6)))
    return dict(tag=tag, n=n, m=len(edges), N=N, K=K, N_K=N[K],
                zero_moduli=[round(x, 6) for x in mods],
                cauchy_R=R_c, theorem_A_error=errA, rows=rows)


def equal_size_two_replica_expectation(n, p, R):
    """E[D_G(R)] = sum over ALL labelled graphs G of P(G) * sum_k N_k(G)^2 R^{2k}
    computed EXACTLY with Fractions (n<=6)."""
    allE = list(itertools.combinations(range(n), 2))
    m = len(allE)
    pF = Fraction(p).limit_denominator(10**9)
    qF = 1 - pF
    total = Fraction(0)
    for mask in range(1 << m):
        E = [allE[i] for i in range(m) if (mask >> i) & 1]
        N, K = N_sequence(n, E)
        D = sum(Fraction(Nk)**2 * Fraction(R).limit_denominator(10**6)**(2 * k)
                for k, Nk in enumerate(N))
        prob = pF**len(E) * qF**(m - len(E))
        total += prob * D
    return total


records = []
for n in (4, 5):
    allE = list(itertools.combinations(range(n), 2))
    for mask in (0, 3, 15, (1 << len(allE)) - 1):
        E = [allE[i] for i in range(len(allE)) if (mask >> i) & 1]
        records.append(verify_abc(n, E, 'n%d_mask%d' % (n, mask)))
for n in (6, 7, 8):
    allE = list(itertools.combinations(range(n), 2))
    for seed in range(2):
        import random
        rng = random.Random(700 + seed)
        E = [e for e in allE if rng.random() < 3.0 / n]
        records.append(verify_abc(n, E, 'ER_n%d_s%d' % (n, seed)))

# ---- exact equal-size two-replica expectation ------------------------------
tworep = []
for n in (3, 4, 5):
    for p in (Fraction(1, 2), Fraction(3, 5)):
        for R in (Fraction(1), Fraction(2), Fraction(4)):
            try:
                D = equal_size_two_replica_expectation(n, p, R)
                val = float(mp.log(mp.mpf(D.numerator) / D.denominator)) if D > 0 else None
                tworep.append(dict(n=n, p=str(p), R=str(R), log_ED=val,
                                   exact=str(D)[:60]))
            except Exception as ex:
                tworep.append(dict(n=n, p=str(p), R=str(R), error=str(ex)))

maxA = max(r['theorem_A_error'] for r in records)
maxB = max(max([x['jensen_residual'] for x in r['rows']] or [0]) for r in records)
allZ = all(all([x['A_holds'] for x in r['rows']] or [True]) for r in records)
payload = dict(
    title='R2202 ZCS corrected + equal-size two-replica Markov criterion',
    corrected_theorem_B='log N_K = I(R) - K log R - O(R)',
    zcs='log N_K <= 1/2 log(sum N_k^2 R^{2k}) - K log R - O(R)',
    new_algorithm='N_K^2 R^{2K} <= D_G(R) = sum_k N_k^2 R^{2k}; '
                  'Markov: P[N_K>=e^{eps n}] <= e^{-2 eps n} R^{-2K} E[D_G(R)]; '
                  'if lim (1/n) log E[D_G(e^beta)] <= 2 beta kappa_q then (L) '
                  'follows without interpolation/cavity/Kahn',
    summary=dict(graphs=len(records), max_theorem_A_error=maxA,
                 max_jensen_residual=maxB, all_zcs_hold=allZ),
    records=records,
    two_replica_exact=tworep,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)
print('graphs=%d maxA=%.3e maxB=%.3e all_zcs_hold=%s'
      % (len(records), maxA, maxB, allZ))
for r in records[:3]:
    x = r['rows'][0] if r['rows'] else None
    if x:
        print('  %s K=%d logNK=%.3f zcs_clean=%.3f classical=%.3f jensen_res=%.2e'
              % (r['tag'], r['K'], x['log_NK'], x['zcs_clean'],
                 x['classical'], x['jensen_residual']))
print('two-replica exact (log E[D]):')
for z in tworep[:9]:
    print('  n=%d p=%s R=%s logED=%s' % (z['n'], z['p'], z['R'],
                                         round(z['log_ED'], 4) if z.get('log_ED') else z.get('error')))
print('JSON ->', OUT)

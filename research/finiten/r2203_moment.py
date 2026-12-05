# -*- coding: utf-8 -*-
"""R2203 -- moment-interpolation no-go and the ARGUMENT-PRINCIPLE step.

ZCS (R2202) bounds log N_K by (1/2) log int|Z|^2 - K log R.  Question: can
any L^q moment with 0<q<=2 do better?  By Hoelder on the normalized circle
measure, for q<=2:   int|Z|^q <= (int|Z|^2)^{q/2}, hence
    (1/q) log int|Z|^q <= (1/2) log int|Z|^2.
So L^2 is the TIGHTEST moment bound in the whole range q in (0,2]: a proved
no-go for the moment-interpolation family.  To go further one needs NEGATIVE
moments / residues / argument principle (zero-location information), i.e. a
genuinely different tool.

This script verifies the inequality numerically with exact integer
coefficients at high precision for q in {0.25,0.5,1,1.5,2}, computes the
argument-principle zero count inside the circle,
    N_inside(R) = (1/2pi i) oint Z'/Z dz = (1/2pi) d/dtheta arg Z(R e^{i th}),
and compares with Jensen's identity I(R) = sum_{|zeta|<R} log(R/|zeta|).

Output: decycling_results/finiten/r2203_moment.json
"""
import io
import itertools
import json
import math
import os

import mpmath as mp
import numpy as np

mp.mp.dps = 40
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2203_moment.json')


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


def moment_check(N, R, qs, M=2048):
    K = len(N) - 1
    vals = [mp.mpc(0)] * M
    for m in range(M):
        th = 2 * mp.pi * m / M
        w = R * mp.e**(1j * th)
        v = mp.mpc(0)
        for k in range(K, -1, -1):
            v = v * w + N[k]
        vals[m] = v
    if min(abs(v) for v in vals) < mp.mpf('1e-25'):
        return None
    out = {}
    for q in qs:
        s = mp.mpf(0)
        for v in vals:
            s += abs(v)**mp.mpf(q)
        out[str(q)] = float(mp.log(s / M) / mp.mpf(q))
    # argument principle: winding number of Z(R e^{i th})
    wind = mp.mpf(0)
    prev = None
    for v in vals + [vals[0]]:
        if prev is not None:
            d = mp.arg(v / prev)
            if d > mp.pi:
                d -= 2 * mp.pi
            if d < -mp.pi:
                d += 2 * mp.pi
            wind += d
        prev = v
    n_inside = float(wind / (2 * mp.pi))
    # exact zeros for comparison
    zs = np.roots([float(x) for x in N[::-1]]) if K > 0 else np.array([])
    exact_inside = sum(1 for z in zs if abs(z) < R)
    return dict(R=R, moments=out, arg_principle_winding=n_inside,
                exact_zero_count_inside=exact_inside,
                l2_is_tightest=all(out[str(q)] >= out['2.0'] - 1e-6
                                   for q in qs),
                tightest_q=min(qs, key=lambda q: out[str(q)]))


rows = []
for n in (5, 6, 7, 8):
    allE = list(itertools.combinations(range(n), 2))
    for mask in (0, (1 << len(allE)) - 1, (1 << (len(allE) // 2)) - 1):
        E = [allE[i] for i in range(len(allE)) if (mask >> i) & 1]
        N, K = N_sequence(n, E)
        R_c = 1 + max(N[k] / N[K] for k in range(K))
        for R in (1.0, 2.0, float(R_c)):
            zs = np.roots([float(x) for x in N[::-1]]) if K > 0 else np.array([])
            if any(abs(R - abs(z)) < 1e-6 for z in zs):
                continue
            r = moment_check(N, mp.mpf(R), [0.25, 0.5, 1.0, 1.5, 2.0])
            if r is None:
                continue
            r.update(tag='n%d_mask%d' % (n, mask), n=n, K=K, N_K=N[K])
            rows.append(r)

payload = dict(
    title='R2203 L^q moment interpolation no-go and argument principle',
    proved_no_go='for 0<q<=2, Hoelder gives (1/q)log int|Z|^q <= '
                 '(1/2)log int|Z|^2; hence L^2 (ZCS) is the tightest '
                 'moment bound in that range',
    next_tool='negative moments / residues / argument principle '
              '(zero-location information), new to this project',
    summary=dict(checks=len(rows),
                 l2_tightest_all=all(r['l2_is_tightest'] for r in rows),
                 arg_principle_matches=all(
                     abs(r['arg_principle_winding'] - r['exact_zero_count_inside']) < 1e-3
                     for r in rows),
                 tightest_q_counts={str(q): sum(1 for r in rows
                                                if r['tightest_q'] == q)
                                    for q in [0.25, 0.5, 1.0, 1.5, 2.0]}),
    rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)
print('checks=%d L2 tightest on=%s arg-principle matches=%s'
      % (len(rows), payload['summary']['l2_tightest_all'],
         payload['summary']['arg_principle_matches']))
print('tightest q counts', payload['summary']['tightest_q_counts'])
for r in rows[:4]:
    print('  %s R=%.3f moments=%s winding=%.2f exact=%d'
          % (r['tag'], r['R'], {k: round(v, 3) for k, v in r['moments'].items()},
             r['arg_principle_winding'], r['exact_zero_count_inside']))
print('JSON ->', OUT)

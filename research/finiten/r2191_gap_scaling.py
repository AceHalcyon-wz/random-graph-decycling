# -*- coding: utf-8 -*-
"""R2191 -- finite-size scaling of the circuit-LP gap, and the 'shared source'
test: is the fractional gap proportional to the known obstacles
(Xi_c degree-deficit rate, Delta(c) saturation overshoot, LP gap)?

For G(n,c/n) with c FIXED, a minimal violator of e(B)<=|B| needs |B| = Theta(n)
(expected edges c s^2/(2n) >= s+1 => s >= 2n/c), so circuits are GLOBAL for
large n.  If the LP gap/n converges to a positive constant, the circuit
hypergraph is asymptotically non-ideal and the obstacle is shared with the
degree/edge LP (§6.3).  If gap/n -> 0, E_0 = LP* whp and the explicit LP dual
becomes a new rigorous route to P1a.

Output: decycling_results/finiten/r2191_gap_scaling.json
"""
import io
import itertools
import json
import math
import os
import random

import numpy as np
from scipy.optimize import linprog

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2191_gap_scaling.json')


def masks(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def edge_count(adj, S):
    e, ss = 0, S
    while ss:
        bit = ss & -ss
        ss ^= bit
        v = bit.bit_length() - 1
        e += (adj[v] & S).bit_count()
    return e // 2


def is_pf(adj, S):
    rem = S
    while rem:
        low = rem & -rem
        comp, frontier = low, low
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            v = bit.bit_length() - 1
            nb = adj[v] & S & ~comp
            comp |= nb
            frontier |= nb
        if edge_count(adj, comp) > comp.bit_count():
            return False
        rem &= ~comp
    return True


def circuits(n, adj):
    C = []
    full = (1 << n) - 1
    for S in range(1, 1 << n):
        v = S.bit_count()
        if v < 3:
            continue
        if edge_count(adj, S) <= v:
            continue
        ok = True
        ss = S
        while ss:
            bit = ss & -ss
            ss ^= bit
            T = S ^ bit
            if edge_count(adj, T) > T.bit_count():
                ok = False
                break
        if ok:
            C.append(S)
    return C


def lp_value(n, C):
    if not C:
        return float(n)
    A = np.zeros((len(C), n))
    b = np.zeros(len(C))
    for i, B in enumerate(C):
        bb = B
        while bb:
            bit = bb & -bb
            bb ^= bit
            A[i, bit.bit_length() - 1] = 1.0
        b[i] = B.bit_count() - 1
    res = linprog(-np.ones(n), A_ub=A, b_ub=b,
                  bounds=[(0, 1)] * n, method='highs')
    return float(-res.fun) if res.success else None


def analyse(n, cval, seed):
    rng = random.Random(20261104 + 1000 * seed + 17 * n + cval)
    E = [e for e in itertools.combinations(range(n), 2)
         if rng.random() < cval / n]
    adj = masks(n, E)
    maxpf = 0
    for S in range(1 << n):
        if is_pf(adj, S) and S.bit_count() > maxpf:
            maxpf = S.bit_count()
    C = circuits(n, adj)
    lp = lp_value(n, C)
    sizes = [B.bit_count() for B in C]
    return dict(n=n, c=cval, seed=seed, m=len(E), maxpf=maxpf,
                E0=n - maxpf, LP=lp, gap=(lp - maxpf) if lp is not None else None,
                gap_per_n=((lp - maxpf) / n) if lp is not None else None,
                n_circuits=len(C),
                min_circuit=min(sizes) if sizes else None,
                mean_circuit=(sum(sizes) / len(sizes)) if sizes else None,
                max_circuit=max(sizes) if sizes else None)


rows = []
for n in range(7, 14):
    for cval in (2, 3, 4, 6, 8):
        for seed in range(4):
            rows.append(analyse(n, cval, seed))

agg = []
for cval in (2, 3, 4, 6, 8):
    for n in range(7, 14):
        sub = [r for r in rows if r['c'] == cval and r['n'] == n]
        ok = [r['gap_per_n'] for r in sub if r['gap_per_n'] is not None]
        agg.append(dict(c=cval, n=n, graphs=len(sub),
                        mean_gap=sum(r['gap'] for r in sub if r['gap']) / len(sub),
                        mean_gap_per_n=sum(ok) / len(ok) if ok else None,
                        max_gap=max((r['gap'] for r in sub if r['gap']), default=0),
                        frac_with_gap=sum(1 for r in sub
                                          if r['gap'] and r['gap'] > 1e-7) / len(sub),
                        mean_min_circuit=(sum(r['min_circuit'] for r in sub
                                              if r['min_circuit']) / len([r for r in sub
                                                                         if r['min_circuit']])
                                          if any(r['min_circuit'] for r in sub) else None),
                        mean_n_circuits=sum(r['n_circuits'] for r in sub) / len(sub)))

payload = dict(
    title='R2191 finite-size scaling of the circuit-LP gap',
    question='does gap/n -> 0 (then E_0 = LP* whp, explicit dual route) '
             'or gap/n -> const > 0 (asymptotically non-ideal clutter, shared '
             'with §6.3 degree/edge LP obstacle)?',
    theory='a minimal violator needs |B| >= ~2n/c, so circuits are global at '
           'fixed c and large n',
    summary=dict(graphs=len(rows), n_range=[7, 13],
                 c_values=[2, 3, 4, 6, 8]),
    aggregate=agg,
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
for cval in (2, 3, 4, 6, 8):
    line = [a for a in agg if a['c'] == cval]
    print('c=%d: ' % cval + ' | '.join('n%d g/n=%.3f f=%.2f cs=%.1f' %
          (a['n'], a['mean_gap_per_n'], a['frac_with_gap'],
           a['mean_min_circuit'] or 0) for a in line))
print('JSON ->', OUT)

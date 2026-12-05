# -*- coding: utf-8 -*-
"""R2190 -- NEW STRUCTURE outside the loaded routes: circuit-constrained LP.

A pseudoforest A is exactly an independent set of the hypergraph of minimal
violators of e(B) <= |B|:
    C = { B : e(B) > |B| and e(B - v) <= |B| - 1 for every v in B }.
These C are the CIRCUITS of the VERTEX pseudoforest family (not a matroid --
KILL LIST).  The natural LP relaxation of max induced pseudoforest is

    LP* = max sum_v x_v   s.t.  sum_{v in B} x_v <= |B|-1  (all B in C),
                                0 <= x_v <= 1.

Questions (all exact on small graphs):
  1. Is LP* integral (== n - E_0) on every graph?  If not, how large is the
     fractional gap and which circuits cause it?
  2. Compare the circuit-LP gap with the degree/edge LP gaps already in the
     document (§6.3, Xi_c), testing whether the obstacles share ONE source.
  3. Compare E_0 (pseudoforest decycling) with phi (forest decycling) and with
     packing numbers of vertex-disjoint circuits.

If LP* turned out integral (or gap o(n) whp), P1a would reduce to an explicit
LP dual with no interpolation/cavity input.  If the gap persists, we locate
its exact combinatorial carrier.

Output: decycling_results/finiten/r2190_circuit_lp.json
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
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2190_circuit_lp.json')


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


def is_forest(adj, S):
    """G[S] acyclic <=> e(S) = |S| - #components(S)."""
    rem = S
    comps = 0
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
        comps += 1
        rem &= ~comp
    return edge_count(adj, S) == S.bit_count() - comps


def is_pf(adj, S):
    """G[S] pseudoforest <=> every component has e <= v."""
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
    """minimal violators of e(B) <= |B|."""
    C = []
    for S in range(1, 1 << n):
        v = S.bit_count()
        if edge_count(adj, S) <= v:
            continue
        minimal = True
        ss = S
        while ss:
            bit = ss & -ss
            ss ^= bit
            T = S ^ bit
            if edge_count(adj, T) > T.bit_count():
                minimal = False
                break
        if minimal:
            C.append(S)
    return C


def circuit_packing(C):
    """greedy + exact ILP-free maximum vertex-disjoint circuit packing (small n)."""
    best = [0]
    def rec(used, cnt, start):
        if cnt + sum(1 for B in C[start:] if not (B & used)) <= best[0]:
            return
        best[0] = max(best[0], cnt)
        for i in range(start, len(C)):
            B = C[i]
            if B & used:
                continue
            rec(used | B, cnt + 1, i + 1)
    rec(0, 0, 0)
    return best[0]


def solve_lp(n, C):
    if not C:
        return float(n), None
    A = np.zeros((len(C), n))
    b = np.zeros(len(C))
    for i, B in enumerate(C):
        bb = B
        sz = B.bit_count()
        while bb:
            bit = bb & -bb
            bb ^= bit
            A[i, bit.bit_length() - 1] = 1.0
        b[i] = sz - 1
    res = linprog(-np.ones(n), A_ub=A, b_ub=b,
                  bounds=[(0, 1)] * n, method='highs')
    if not res.success:
        return None, str(res.message)
    return float(-res.fun), res.x


def analyse(n, edges, tag):
    adj = masks(n, edges)
    pf = [S for S in range(1 << n) if is_pf(adj, S)]
    fo = [S for S in range(1 << n) if is_forest(adj, S)]
    maxpf = max(S.bit_count() for S in pf)
    maxfo = max(S.bit_count() for S in fo)
    E0 = n - maxpf
    phi = n - maxfo
    C = circuits(n, adj)
    lp, x_or_msg = solve_lp(n, C)
    msg = x_or_msg if isinstance(x_or_msg, str) else None
    gap = (lp - maxpf) if lp is not None else None
    pack = circuit_packing(C) if C else 0
    frac = None
    if lp is not None and x_or_msg is not None and not isinstance(x_or_msg, str):
        x = x_or_msg
        frac = float(np.sum(np.minimum(x, 1 - x)))
    return dict(tag=tag, n=n, m=len(edges), E0=E0, phi=phi,
                maxpf=maxpf, maxfo=maxfo,
                n_circuits=len(C),
                circuit_sizes=sorted({B.bit_count() for B in C}),
                max_circuit_size=max((B.bit_count() for B in C), default=0),
                LP=lp, LP_gap=gap, LP_message=msg,
                fractional_mass=frac,
                circuit_packing=pack,
                phi_minus_E0=phi - E0)


rows = []
random.seed(20261104)
for n in (4, 5):
    allE = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(allE)):
        E = [allE[i] for i in range(len(allE)) if (mask >> i) & 1]
        rows.append(analyse(n, E, 'n%d_all_%d' % (n, mask)))
for n in (6, 7, 8, 9, 10):
    for seed in range(14):
        cval = random.choice([2, 3, 4, 6])
        E = [e for e in itertools.combinations(range(n), 2)
             if random.random() < cval / n]
        rows.append(analyse(n, E, 'n%d_rand%d_c%d' % (n, seed, cval)))
for (a, b) in [(3, 3), (3, 4), (4, 4), (4, 6), (5, 5)]:
    n = a + b
    E = [(i, j) for i in range(a) for j in range(a, n)]
    rows.append(analyse(n, E, 'K_%d_%d' % (a, b)))

ok = [r for r in rows if r['LP'] is not None]
integral = [r for r in ok if abs(r['LP_gap']) < 1e-7]
gaps = [r['LP_gap'] for r in ok if r['LP_gap'] is not None]
payload = dict(
    title='R2190 circuit-constrained LP for the induced pseudoforest problem',
    LP='max sum x_v s.t. sum_{v in B} x_v <= |B|-1 for every minimal '
       'violator B of e(B)<=|B|; 0<=x_v<=1',
    summary=dict(graphs=len(rows), lp_solved=len(ok),
                 lp_integral=len(integral),
                 gap_min=min(gaps) if gaps else None,
                 gap_max=max(gaps) if gaps else None,
                 gap_mean=sum(gaps) / len(gaps) if gaps else None,
                 graphs_with_circuits=sum(1 for r in rows if r['n_circuits'] > 0),
                 max_circuit_size=max(r['max_circuit_size'] for r in rows)),
    interpretation='LP integrality would give an exact LP dual for E_0 with no '
                   'cavity input. A persisting gap localises the shared '
                   'obstacle across routes (LP gap, degree deficit, Kahn, '
                   'min-sum) in the vertex-circuit hypergraph.',
    examples=[dict(tag=r['tag'], n=r['n'], m=r['m'], E0=r['E0'], phi=r['phi'],
                   maxpf=r['maxpf'], n_circuits=r['n_circuits'],
                   LP=round(r['LP'], 6) if r['LP'] is not None else None,
                   LP_gap=round(r['LP_gap'], 6) if r['LP_gap'] is not None else None,
                   packing=r['circuit_packing'])
              for r in rows[:8] + [x for x in rows if x['LP_gap'] and x['LP_gap'] > 0.5][:6]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('graphs=%d lp_solved=%d integral=%d' % (len(rows), len(ok), len(integral)))
print('gap min/mean/max:', payload['summary']['gap_min'],
      payload['summary']['gap_mean'], payload['summary']['gap_max'])
for r in rows[:4]:
    print(' ', r['tag'], 'n=%d m=%d E0=%d phi=%d circuits=%d LP=%.4f gap=%.4f packing=%d'
          % (r['n'], r['m'], r['E0'], r['phi'], r['n_circuits'],
             r['LP'] if r['LP'] is not None else -1,
             r['LP_gap'] if r['LP_gap'] is not None else -1,
             r['circuit_packing']))
print('JSON ->', OUT)

# -*- coding: utf-8 -*-
"""R2184 follow-up: the PROVED heredity lemma g(B) <= g(A)-1 yields a
variance-only sufficient condition for R_k increasing.

Coupling: pick (B,v) uniformly with B in A_{k+1}, v in B; then A=B\\{v} has law
nu_k(A) proportional to g(A) mu_k(A).  Hence
  gbar_{k+1} = E_{mu_{k+1}}[g] <= E_{nu_k}[g] - 1
             = gbar_k - 1 + Var_{mu_k}(g)/gbar_k.
R2183-A(E2): R_{k+1} >= R_k  <=>  gbar_{k+1} <= (k+2)/(k+1) * gbar_k.
Therefore a SUFFICIENT condition is
  Var_{mu_k}(g)/gbar_k  <=  1 + gbar_k/(k+1).      (VC)
This script checks the lemma chain exactly on ER-typical graphs and on the
K_{a,b} counterexamples, and reports where (VC) fails.

Output: decycling_results/finiten/r2184_variance.json
"""
import io
import itertools
import json
import math
import os
import random
from fractions import Fraction

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2184_variance.json')


def masks(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def is_pf(adj, A):
    rem = A
    while rem:
        low = rem & -rem
        comp, frontier = low, low
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            u = bit.bit_length() - 1
            nb = adj[u] & A & ~comp
            comp |= nb
            frontier |= nb
        ec, cc = 0, comp
        while cc:
            bit = cc & -cc
            cc ^= bit
            u = bit.bit_length() - 1
            ec += (adj[u] & comp).bit_count()
        if ec // 2 > comp.bit_count():
            return False
        rem &= ~comp
    return True


def analyse(n, edges, tag):
    adj = masks(n, edges)
    full = (1 << n) - 1
    pfsets = [[] for _ in range(n + 1)]
    for A in range(1 << n):
        if is_pf(adj, A):
            pfsets[A.bit_count()].append(A)
    K = max(k for k, v in enumerate(pfsets) if v)
    Ns = [len(v) for v in pfsets[:K + 1]]
    gcache = {}
    def g(A):
        if A not in gcache:
            rest, cnt = full & ~A, 0
            while rest:
                bit = rest & -rest
                rest ^= bit
                if is_pf(adj, A | bit):
                    cnt += 1
            gcache[A] = cnt
        return gcache[A]
    out = []
    for k in range(K):
        gl = [g(A) for A in pfsets[k]]
        if not gl:
            continue
        gb = sum(gl) / len(gl)
        var = sum((x - gb) ** 2 for x in gl) / len(gl)
        lhs = var / gb if gb > 0 else float('inf')
        rhs = 1 + gb / (k + 1)
        # R_{k+1} >= R_k from counts (k <= K-2)
        Rinc = None
        if k + 2 < len(Ns):
            Rinc = (Ns[k + 1] ** 2 >= Ns[k] * Ns[k + 2])
        # exact lemma chain: gbar_{k+1} <= gbar_k - 1 + var/gbar_k
        chain = None
        if k + 1 <= K and pfsets[k + 1]:
            gb1 = sum(g(A) for A in pfsets[k + 1]) / len(pfsets[k + 1])
            chain = bool(gb1 <= gb - 1 + (var / gb if gb > 0 else 0) + 1e-9)
        out.append(dict(k=k, gbar=gb, var=var, VC_lhs=lhs, VC_rhs=rhs,
                        VC_holds=bool(lhs <= rhs + 1e-9),
                        R_increasing=Rinc, lemma_chain_holds=chain))
    return dict(tag=tag, n=n, m=len(edges), K=K, Ns=Ns, layers=out,
                all_VC_hold=all(x['VC_holds'] for x in out),
                all_R_increasing=all(x['R_increasing'] for x in out
                                     if x['R_increasing'] is not None),
                all_lemma_chain_hold=all(x['lemma_chain_holds'] for x in out
                                         if x['lemma_chain_holds'] is not None),
                VC_implies_R_increasing=all(
                    (x['R_increasing'] is None) or (not x['VC_holds']) or x['R_increasing']
                    for x in out))


rows = []
random.seed(20261104)
# ER-typical graphs, c = 3,4,6
for n in (9, 10, 11, 12):
    for c in (3, 4, 6):
        for seed in range(3):
            p = c / n
            edges = [e for e in itertools.combinations(range(n), 2)
                     if random.random() < p]
            rows.append(analyse(n, edges, 'ER_n%d_c%d_s%d' % (n, c, seed)))
# K_{a,b} counterexample family
for (a, b) in [(4, 6), (4, 7), (5, 7), (6, 8), (7, 7), (5, 9)]:
    n = a + b
    E = [(i, j) for i in range(a) for j in range(a, n)]
    rows.append(analyse(n, E, 'K_%d_%d' % (a, b)))

er = [r for r in rows if r['tag'].startswith('ER')]
kb = [r for r in rows if r['tag'].startswith('K_')]
summary = dict(
    graphs=len(rows), er_graphs=len(er), bipartite_graphs=len(kb),
    er_all_R_increasing=sum(1 for r in er if r['all_R_increasing']),
    er_all_VC_hold=sum(1 for r in er if r['all_VC_hold']),
    er_VC_implies_R=sum(1 for r in er if r['VC_implies_R_increasing']),
    er_all_lemma_chain=sum(1 for r in er if r['all_lemma_chain_hold']),
    kb_R_violations=sum(1 for r in kb if not r['all_R_increasing']),
    kb_VC_failures=sum(1 for r in kb if not r['all_VC_hold']),
    kb_lemma_chain_failures=sum(1 for r in kb if not r['all_lemma_chain_hold']),
)
payload = dict(
    title='R2184 variance sufficient condition for R_k increasing',
    lemma='g(B) <= g(A)-1 for A=B\\{v} (heredity); exact over 247550 pairs',
    chain='gbar_{k+1} <= gbar_k - 1 + Var_{mu_k}(g)/gbar_k',
    sufficient_condition='Var_{mu_k}(g)/gbar_k <= 1 + gbar_k/(k+1)   (VC)',
    implication='(VC) => gbar_{k+1} <= (k+2)/(k+1) gbar_k => R_{k+1} >= R_k',
    summary=summary,
    er_examples=[dict(tag=r['tag'], Ns=r['Ns'],
                      layers=r['layers'][:8]) for r in er[:3]],
    bipartite_examples=[dict(tag=r['tag'], Ns=r['Ns'],
                             failing_layers=[x for x in r['layers'] if not x['VC_holds']][:4],
                             R_violating_layers=[x['k'] for x in r['layers']
                                                 if x['R_increasing'] is False])
                        for r in kb[:6]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('summary:', summary)
for r in kb[:4]:
    bad = [x['k'] for x in r['layers'] if not x['VC_holds']]
    rv = [x['k'] for x in r['layers'] if x['R_increasing'] is False]
    print('  %-10s Ns=%s VC_fail_layers=%s R_violations=%s' %
          (r['tag'], r['Ns'], bad, rv))
print('JSON ->', OUT)

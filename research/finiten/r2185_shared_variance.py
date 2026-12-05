# -*- coding: utf-8 -*-
"""R2185: ONE variance hypothesis serves BOTH (U) and (L).

pi_ref(f;mu) = exp(-x)(1+x), x = mu(1-f).
Derivatives (sympy): d pi/df = mu*x*exp(-x) with sup_{x>=0} = mu/e;
                     d2 pi/df2 = -mu^2(1-x)exp(-x) with |.| <= mu^2.
Hence for f(A) distributed under mu_k (uniform on pseudoforest k-sets):
  |E[pi_ref(f)] - pi_ref(fbar)| <= (mu^2/2) Var(f),
  Var(pi_ref(f))                <= (mu^2/e^2) Var(f).
Consequences (R2182/R2184 chains):
  (U) Var(f) <= e^2 pi_k^2/(mu^2(k+1))  => (VC) => R_{k+1}>=R_k => slope
      half-side collapses to the top layer R_{K-1}<=beta*.
  (L) Var(f) <= C/n  =>  Lambda_k = Lambda_ref(fbar_k) + O(mu^2 Var(f)/pi_k)
      per layer, total o(n): the R2179-A(ii) integral equation becomes an
      asymptotic theorem rather than a model identity.
So the SAME second moment of f suppresses the higher-order terms on both sides
-- a precise (not additive-cancellation) form of the user's conjecture.

Exact enumeration computes f(A) = fraction of A-vertices lying in TREE
components (e = v-1) of G[A], per layer, for ER graphs and the K_{a,b}
counterexample family.

Output: decycling_results/finiten/r2185_shared_variance.json
"""
import io
import itertools
import json
import math
import os
import random
from fractions import Fraction

import mpmath as mp
import sympy as sp

mp.mp.dps = 40
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2185_shared_variance.json')

# ---------------------------------------------------------------------------
# 1. symbolic derivatives and sharp constants
# ---------------------------------------------------------------------------
mu, f, x = sp.symbols('mu f x', positive=True)
pi = sp.exp(-mu * (1 - f)) * (1 + mu * (1 - f))
d1 = sp.simplify(sp.diff(pi, f))
d2 = sp.simplify(sp.diff(pi, f, 2))
# sup of mu*x*e^{-x} over x>=0 is mu/e at x=1
xv = sp.symbols('xv', nonnegative=True)
sup_d1 = sp.simplify(sp.diff(mu * xv * sp.exp(-xv), xv))
crit = sp.solve(sp.Eq(sup_d1, 0), xv)
sharp1 = sp.simplify((mu * xv * sp.exp(-xv)).subs(xv, 1))
# |d2| = mu^2 |(1-x)e^{-x}| <= mu^2 (max at x=0)
sharp2 = mu**2
sym = dict(pi_ref=str(pi), d1=str(d1), d2=str(d2),
           sup_d1=str(sharp1), d1_critical_points=[str(c) for c in crit],
           sup_abs_d2=str(sharp2),
           d1_rewrite_check=bool(sp.simplify(d1 - mu * (mu * (1 - f)) *
                                             sp.exp(-mu * (1 - f))) == 0))

# ---------------------------------------------------------------------------
# 2. exact per-layer f(A) statistics
# ---------------------------------------------------------------------------
def masks(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def pf_structure(adj, A):
    """return (is_pf, tree_vertex_count) for induced subgraph G[A]."""
    rem, tree_vertices = A, 0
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
        e2 = ec // 2
        v2 = comp.bit_count()
        if e2 > v2:
            return False, 0
        if e2 == v2 - 1:
            tree_vertices += v2
        rem &= ~comp
    return True, tree_vertices


def addable(n, adj, A, full):
    rest, cnt = full & ~A, 0
    while rest:
        bit = rest & -rest
        rest ^= bit
        if pf_structure(adj, A | bit)[0]:
            cnt += 1
    return cnt


def analyse(n, edges, tag, c=None):
    adj = masks(n, edges)
    full = (1 << n) - 1
    layers = [[] for _ in range(n + 1)]      # list of (A, fA, gA)
    for A in range(1 << n):
        ok, tv = pf_structure(adj, A)
        if ok:
            k = A.bit_count()
            fA = Fraction(tv, k) if k else Fraction(0)
            layers[k].append((A, fA))
    K = max(k for k, v in enumerate(layers) if v)
    Ns = [len(v) for v in layers[:K + 1]]
    out = []
    for k in range(1, K + 1):
        fs = [float(z[1]) for z in layers[k]]
        fb = sum(fs) / len(fs)
        vf = sum((z - fb) ** 2 for z in fs) / len(fs)
        gs = [addable(n, adj, A, full) for (A, _) in layers[k]]
        gb = sum(gs) / len(gs)
        vg = sum((z - gb) ** 2 for z in gs) / len(gs)
        pik = gb / (n - k) if n > k else 0.0
        # mu_k uses the ER parameter c when supplied; else report structure only
        row = dict(k=k, N_k=len(layers[k]), fbar=fb, var_f=vf,
                   gbar=gb, var_g=vg, pi_k=pik,
                   VC_lhs=(vg / gb if gb > 0 else float('inf')),
                   VC_rhs=1 + gb / (k + 1),
                   VC_holds=bool((vg / gb if gb > 0 else float('inf')) <= 1 + gb / (k + 1) + 1e-9),
                   R_increasing=(Ns[k] ** 2 >= Ns[k - 1] * Ns[k + 1]
                                 if k + 1 <= K else None))
        if c is not None:
            muk = c * k / n
            xbar = muk * (1 - fb)
            piref_bar = math.exp(-xbar) * (1 + xbar)
            row.update(mu_k=muk, Lambda_ref_fbar=-math.log(piref_bar),
                       Lambda_k_exact=-math.log(pik) if pik > 0 else None,
                       jensen_bound=0.5 * muk ** 2 * vf,
                       var_pi_bound=(muk ** 2 / math.e ** 2) * vf,
                       VC_threshold_var_f=(math.e ** 2 * pik ** 2) / (muk ** 2 * (k + 1))
                       if muk > 0 else None)
        out.append(row)
    # k=K is the maximum layer where gbar_K=0 by maximality, so (VC) is void
    # there; exclude it exactly as R2184 did (that script ranged k=0..K-1).
    inner = [z for z in out if z['k'] < K]
    return dict(tag=tag, n=n, m=len(edges), c=c, K=K, Ns=Ns, layers=out,
                max_var_f=max(z['var_f'] for z in inner),
                n_times_max_var_f=max(z['var_f'] for z in inner) * n,
                all_VC_hold=all(z['VC_holds'] for z in inner),
                all_R_increasing=all(z['R_increasing'] for z in out
                                     if z['R_increasing'] is not None))


rows = []
random.seed(20261104)
for n in (8, 9, 10, 11):
    for c in (3, 4, 6):
        for seed in range(2):
            E = [e for e in itertools.combinations(range(n), 2)
                 if random.random() < c / n]
            rows.append(analyse(n, E, 'ER_n%d_c%d_s%d' % (n, c, seed), c=c))
for (a, b) in [(4, 6), (4, 7), (5, 7), (6, 8)]:
    n = a + b
    E = [(i, j) for i in range(a) for j in range(a, n)]
    rows.append(analyse(n, E, 'K_%d_%d' % (a, b), c=None))

er = [r for r in rows if r['tag'].startswith('ER')]
kb = [r for r in rows if r['tag'].startswith('K_')]
summary = dict(
    graphs=len(rows), er=len(er), bipartite=len(kb),
    er_all_R_increasing=sum(1 for r in er if r['all_R_increasing']),
    er_all_VC_hold=sum(1 for r in er if r['all_VC_hold']),
    er_max_var_f=max(r['max_var_f'] for r in er),
    er_max_n_times_var_f=max(r['n_times_max_var_f'] for r in er),
    kb_max_var_f=max(r['max_var_f'] for r in kb),
    kb_all_VC_hold=sum(1 for r in kb if r['all_VC_hold']),
    kb_R_violations=sum(1 for r in kb if not r['all_R_increasing']),
)
payload = dict(
    title='R2185 one variance hypothesis serves (U) and (L)',
    symbolic=sym,
    laplace_bounds=dict(
        jensen='|E[pi_ref(f)]-pi_ref(fbar)| <= mu^2 Var(f)/2',
        variance='Var(pi_ref(f)) <= mu^2 Var(f)/e^2'),
    chains=dict(
        U='Var(f) <= e^2 pi_k^2/(mu^2 (k+1)) => (VC) => R_{k+1}>=R_k => '
          '(U) slope half-side collapses to R_{K-1}<=beta*',
        L='Var(f) <= C/n => Lambda_k = Lambda_ref(fbar_k) + O(mu^2 Var(f)/pi_k) '
          'per layer, total o(n); R2179-A(ii) integral equation becomes an '
          'asymptotic theorem'),
    verdict='the two sides are NOT independent: a single second moment of f '
            'suppresses both higher-order terms; this is a shared-concentration '
            'form, not the additive cancellation ruled out in R2182-A(ii)',
    summary=summary,
    er_examples=[dict(tag=r['tag'], n=r['n'], K=r['K'], Ns=r['Ns'],
                      layers=r['layers'][:7]) for r in er[:3]],
    bipartite_examples=[dict(tag=r['tag'], n=r['n'], K=r['K'], Ns=r['Ns'],
                             layers=[dict(k=z['k'], fbar=z['fbar'], var_f=z['var_f'],
                                          VC_holds=z['VC_holds'],
                                          R_increasing=z['R_increasing'])
                                     for z in r['layers'][:8]]) for r in kb],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('sympy:', sym)
print('summary:', summary)
for r in kb[:3]:
    z4 = next(z for z in r['layers'] if z['k'] == 4)
    print('  %-8s var_f max=%.4f ; k=4 fbar=%.4f var_f=%.4f VC=%s R=%s' %
          (r['tag'], r['max_var_f'], z4['fbar'], z4['var_f'],
           z4['VC_holds'], z4['R_increasing']))
print('JSON ->', OUT)

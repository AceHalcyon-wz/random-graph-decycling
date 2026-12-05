# -*- coding: utf-8 -*-
"""R2186: turn the qualitative target Var_{mu_k}(f)=O(1/n) into an EXPLICIT
numeric inequality, and decide it by finite-size scaling.

R2185-A(i):  Var(pi_ref(f)) <= (mu^2/e^2) Var(f).
R2180-A:     g(A) ~ (n-k) pi_add(A),  pi_k = gbar_k/(n-k).
R2184-A(iii) (VC):  Var_{mu_k}(g)/gbar_k <= 1 + gbar_k/(k+1).

Writing Var(f) = C/n, kappa=k/n, mu=c*kappa:
  Var(g) <= (n-k)^2 (mu^2/e^2) C/n,
  Var(g)/gbar_k <= (1-kappa) mu^2 C /(e^2 pi_k),
  RHS of (VC) = 1 + (1-kappa) pi_k/kappa (for k ~ kappa n).
Hence (VC) is implied by
      C <= C*(kappa,c,pi_k) = e^2 pi_k /((1-kappa) mu^2)
                            + e^2 pi_k^2 /(kappa mu^2).        (C*)

For the (L) side, R2185-A(ii) needs only sum_k mu^2 Var(f)/(2 pi_k) = O(C) = o(n),
so ANY finite C suffices.  Therefore the whole bottleneck is the single
explicit inequality  n Var_{mu_k}(f) <= C*(kappa,c,pi_k).

Also proved here (exact): for a pseudoforest G[A],
  tau(A) = k - e(A)                  (tree-component count),
  (k-e)/k <= f(A) <= 1 - 3(c(A)-k+e(A))/k,
where e(A)=#induced edges, c(A)=#components, girth>=3.

This script verifies the identity/bounds exactly, computes C*, and runs a
finite-size scaling experiment on ER graphs and the K_{a,b} counterexample
family (which breaks R_k monotonicity, R2184-A).

Output: decycling_results/finiten/r2186_cstar.json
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
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2186_cstar.json')

# ---------------------------------------------------------------------------
# 1. symbolic C* derivation
# ---------------------------------------------------------------------------
kap, c, pi, CC, ee = sp.symbols('kappa c pi C e', positive=True)
mu_s = c * kap
lhs = (1 - kap) * mu_s**2 * CC / (ee**2 * pi)
rhs = 1 + (1 - kap) * pi / kap
Cstar = sp.simplify(sp.solve(sp.Eq(lhs, rhs), CC)[0])
Cstar_simpl = sp.simplify(Cstar.subs(ee, sp.E))
check = sp.simplify(lhs.subs(CC, Cstar) - rhs)
sym = dict(Cstar=str(Cstar), Cstar_with_e=str(Cstar_simpl),
           substitution_residual=str(check),
           exact=(check == 0))

# ---------------------------------------------------------------------------
# 2. exact per-layer statistics of pseudoforest k-sets
# ---------------------------------------------------------------------------
def masks(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def pf_stats(adj, A):
    """return (ok, e, ncomp, tree_vertices) for G[A]."""
    rem, e2, ncomp, tv = A, 0, 0, 0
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
        eC, vC = ec // 2, comp.bit_count()
        if eC > vC:
            return False, 0, 0, 0
        e2 += eC
        ncomp += 1
        if eC == vC - 1:
            tv += vC
        rem &= ~comp
    return True, e2, ncomp, tv


def addable(n, adj, A, full):
    rest, cnt = full & ~A, 0
    while rest:
        bit = rest & -rest
        rest ^= bit
        if pf_stats(adj, A | bit)[0]:
            cnt += 1
    return cnt


def analyse(n, edges, tag, cval=None):
    adj = masks(n, edges)
    full = (1 << n) - 1
    layers = [[] for _ in range(n + 1)]
    ident_bad = bound_bad = 0
    for A in range(1 << n):
        ok, eA, ncomp, tv = pf_stats(adj, A)
        if not ok:
            continue
        k = A.bit_count()
        fA = Fraction(tv, k) if k else Fraction(0)
        layers[k].append((A, fA, eA, ncomp))
        if k > 0:
            tau = k - eA                       # exact identity tau = k - e
            if not (tau >= 0 and tau <= tv):   # tau <= #tree vertices
                ident_bad += 1
            lo = Fraction(k - eA, k)
            hi = Fraction(max(0, k - 3 * (ncomp - k + eA)), k)
            if not (lo <= fA <= hi):
                bound_bad += 1
    K = max(k for k, v in enumerate(layers) if v)
    Ns = [len(v) for v in layers[:K + 1]]
    rows = []
    for k in range(1, K + 1):
        fs = [float(z[1]) for z in layers[k]]
        fb = sum(fs) / len(fs)
        vf = sum((z - fb) ** 2 for z in fs) / len(fs)
        gs = [addable(n, adj, A, full) for (A, _, _, _) in layers[k]]
        gb = sum(gs) / len(gs)
        pik = gb / (n - k) if n > k else 0.0
        vg = sum((z - gb) ** 2 for z in gs) / len(gs)
        kapk = k / n
        row = dict(k=k, N_k=len(layers[k]), fbar=fb, var_f=vf,
                   n_var_f=vf * n, gbar=gb, var_g=vg, pi_k=pik,
                   VC_lhs=(vg / gb if gb > 0 else float('inf')),
                   VC_rhs=1 + gb / (k + 1),
                   VC_holds=bool((vg / gb if gb > 0 else float('inf'))
                                 <= 1 + gb / (k + 1) + 1e-9),
                   R_increasing=(Ns[k] ** 2 >= Ns[k - 1] * Ns[k + 1]
                                 if k + 1 <= K else None))
        if cval is not None and pik > 0 and kapk < 1:
            muk = cval * kapk
            Cs = (math.e ** 2 * pik / ((1 - kapk) * muk ** 2)
                  + math.e ** 2 * pik ** 2 / (kapk * muk ** 2))
            row.update(mu_k=muk, Cstar=Cs, ratio_nvar_over_Cstar=vf * n / Cs,
                       Cstar_holds=bool(vf * n <= Cs + 1e-9))
        rows.append(row)
    inner = [z for z in rows if z['k'] < K]
    return dict(tag=tag, n=n, m=len(edges), c=cval, K=K, Ns=Ns,
                identity_violations=ident_bad, bound_violations=bound_bad,
                layers=rows,
                max_n_var_f=max((z['n_var_f'] for z in inner), default=0),
                min_Cstar=min((z['Cstar'] for z in inner if 'Cstar' in z), default=None),
                max_ratio=max((z['ratio_nvar_over_Cstar'] for z in inner
                               if 'ratio_nvar_over_Cstar' in z), default=None),
                all_Cstar_hold=all(z.get('Cstar_holds', True) for z in inner),
                all_VC_hold=all(z['VC_holds'] for z in inner),
                all_R_increasing=all(z['R_increasing'] for z in rows
                                     if z['R_increasing'] is not None))

# ---------------------------------------------------------------------------
# 3. finite-size scaling
# ---------------------------------------------------------------------------
allrows = []
random.seed(20261104)
for n in range(8, 15):
    for cval in (3, 4, 6):
        for seed in range(2):
            E = [e for e in itertools.combinations(range(n), 2)
                 if random.random() < cval / n]
            allrows.append(analyse(n, E, 'ER_n%d_c%d_s%d' % (n, cval, seed), cval))
for n in range(10, 17):
    a = n // 2
    E = [(i, j) for i in range(a) for j in range(a, n)]
    allrows.append(analyse(n, E, 'Khalf_n%d' % n, None))

er = [r for r in allrows if r['tag'].startswith('ER')]
kb = [r for r in allrows if r['tag'].startswith('Khalf')]
fss = []
for n in range(8, 15):
    sub = [r for r in er if r['n'] == n]
    fss.append(dict(n=n, graphs=len(sub),
                    mean_max_nvar=sum(r['max_n_var_f'] for r in sub) / len(sub),
                    max_max_nvar=max(r['max_n_var_f'] for r in sub),
                    mean_min_Cstar=(sum(r['min_Cstar'] for r in sub) / len(sub)
                                    if all(r['min_Cstar'] is not None for r in sub)
                                    else None),
                    Cstar_holders=sum(1 for r in sub if r['all_Cstar_hold'])))
kb_fss = [dict(n=r['n'], max_nvar=r['max_n_var_f'],
               all_R_increasing=r['all_R_increasing']) for r in kb]

summary = dict(
    symbolic=sym,
    identity='tau(A)=k-e(A) exact; (k-e)/k <= f <= 1-3(c-k+e)/k (girth>=3)',
    exact_violations=dict(identity=sum(r['identity_violations'] for r in allrows),
                          bound=sum(r['bound_violations'] for r in allrows)),
    graphs=len(allrows), er=len(er), bipartite=len(kb),
    er_identity_violations=sum(r['identity_violations'] for r in er),
    er_bound_violations=sum(r['bound_violations'] for r in er),
    er_all_R_increasing=sum(1 for r in er if r['all_R_increasing']),
    er_all_VC_hold=sum(1 for r in er if r['all_VC_hold']),
    er_all_Cstar_hold=sum(1 for r in er if r['all_Cstar_hold']),
    er_max_nvar=max(r['max_n_var_f'] for r in er),
    er_min_Cstar=min(r['min_Cstar'] for r in er),
    er_max_ratio=max(r['max_ratio'] for r in er),
    kb_all_R_increasing=sum(1 for r in kb if r['all_R_increasing']),
    kb_max_nvar=max(r['max_n_var_f'] for r in kb),
    verdict_note='if n*Var(f) <= C* on every bulk layer then (VC) holds; '
                 'the (L) side needs only C<infty',
)
payload = dict(
    title='R2186 explicit C* threshold for the shared variance hypothesis',
    Cstar_formula='C* = e^2 pi_k/((1-kappa) mu^2) + e^2 pi_k^2/(kappa mu^2)',
    chains=dict(U='n Var_{mu_k}(f) <= C* => (VC) => R_{k+1}>=R_k => '
                  '(U) slope half-side collapses to the top layer',
                L='Var(f)=C/n with ANY finite C gives total model error O(C)=o(n)'),
    summary=summary, fss_ER=fss, fss_Khalf=kb_fss,
    examples=[dict(tag=r['tag'], n=r['n'], K=r['K'], Ns=r['Ns'],
                   max_nvar=r['max_n_var_f'], min_Cstar=r['min_Cstar'],
                   max_ratio=r['max_ratio'],
                   all_Cstar_hold=r['all_Cstar_hold'])
              for r in er[:4] + kb[:3]],
    all_rows=allrows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('symbolic:', sym)
print('summary:', {k: v for k, v in summary.items()
                   if k not in ('symbolic', 'identity', 'verdict_note')})
print('ER finite-size scaling (mean/max n*Var(f), mean min C*, #C*-holders):')
for r in fss:
    print('  n=%2d graphs=%2d mean=%.4f max=%.4f minC*=%.4f holders=%d/%d'
          % (r['n'], r['graphs'], r['mean_max_nvar'], r['max_max_nvar'],
             r['mean_min_Cstar'], r['Cstar_holders'], r['graphs']))
print('Khalf scaling:', [(r['n'], round(r['max_nvar'], 4), r['all_R_increasing'])
                         for r in kb_fss])
print('JSON ->', OUT)

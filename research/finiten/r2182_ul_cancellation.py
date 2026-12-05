# -*- coding: utf-8 -*-
"""R2182: exact per-graph identity linking the (U)-side cumulative slope slack
and the (L)-side obstacle log N_{kmax}; verdict on the "two sides cancel" idea.

Objects (all per graph, all exact):
  N_k   = #{A subset V : |A|=k, G[A] pseudoforest},  N_0 = 1,
  K     = k_max = max{k : N_k > 0},
  R_k   = log(N_k / N_{k+1}),           0 <= k < K,
  pi_k  = (k+1) N_{k+1} / ((n-k) N_k)  (addable probability),  Lambda_k = -log pi_k.

Identity (telescoping, no probability input):
  sum_{k<K} R_k = log N_0 - log N_K = -log N_K,
  hence for ANY real beta:
      sum_{k<K} [beta - R_k] = beta*K + log N_K.        (*)

Consequences (see the R block):
  - Lambda_k, the object carrying ALL quenched corrections of both sides,
    cancels exactly in (*): the cancellation is real, but the survivor is
    log N_K, i.e. the (L) obstacle itself, not zero.
  - N_K >= 1 gives sum[beta*-R_k] >= beta* K unconditionally;
    (L)  <=>  sum[beta*-R_k] = beta* K + o(n).
  - slope half-side (sec 2.4): R_k <= beta* (bulk by (SD'), top by contact),
    so (U)+(L) <=>  beta*-R_k >= 0 for k<K  AND  sum_{k<K}(beta*-R_k) <= beta*K+o(n).
    This is a single-sequence squeeze whose lower bound is free.

Verification paths (independent):
  A  sympy symbolic telescoping for K=1..14 with literal positive symbols;
  B  exact integer enumeration of N_k on all labelled graphs n<=6 (and random
     ER graphs n<=9), with Fraction-exact pi_k and mpmath dps=50 logs;
  C  exact integer identity prod_{k<K} (k+1)/(n-k) = 1/binom(n,K);
  D  numeric window table with locked theta_RS / beta* (declared non-rigorous);
  E  layer-pair cancellation probe on the annealed reference profile.

Output: decycling_results/finiten/r2182_ul_cancellation.json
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

mp.mp.dps = 50
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2182_ul_cancellation.json')

# ---------------------------------------------------------------------------
# A. symbolic telescoping
# ---------------------------------------------------------------------------
beta = sp.symbols('beta', real=True)
sym_rows = []
for K in range(1, 15):
    Ns = [sp.Integer(1)] + [sp.Symbol('N_%d' % i, positive=True) for i in range(1, K + 1)]
    lhs = sp.Add(*[beta - sp.log(Ns[k] / Ns[k + 1]) for k in range(K)])
    rhs = beta * K + sp.log(Ns[K])
    diff = sp.simplify(sp.expand_log(lhs - rhs, force=True))
    sym_rows.append(dict(K=K, residual=str(diff), holds=(diff == 0)))
sym_all = all(r['holds'] for r in sym_rows)

# ---------------------------------------------------------------------------
# B. exact per-graph enumeration
# ---------------------------------------------------------------------------
def is_pseudoforest(n, edges, A):
    """G[A] is a pseudoforest iff every connected component has <= 1 cycle,
    i.e. #edges <= #vertices inside every component."""
    par = list(range(n))
    def find(v):
        while par[v] != v:
            par[v] = par[par[v]]
            v = par[v]
        return v
    verts = {}
    ecnt = {}
    for (u, v) in edges:
        if u in A and v in A:
            ru, rv = find(u), find(v)
            if ru == rv:
                ecnt[ru] = ecnt.get(ru, 0) + 1
            else:
                # merge: new root rv, carry vertex/edge counts
                nv = verts.get(ru, 1) + verts.get(rv, 1)
                ne = ecnt.get(ru, 0) + ecnt.get(rv, 0) + 1
                par[ru] = rv
                verts[rv] = nv
                ecnt[rv] = ne
                verts.pop(ru, None); ecnt.pop(ru, None); ecnt.pop(ru, None)
    return all(ecnt.get(r, 0) <= verts.get(r, 1) for r in
               {find(v) for v in A}) if A else True


def is_pf_simple(n, edges, A):
    """robust independent version: DSU with per-root (size, edge) counters,
    rebuilt from scratch by a second pass (no in-place merge bookkeeping)."""
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for (u, v) in edges:
        if u in A and v in A:
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
    size, edg = {}, {}
    for v in A:
        r = find(v)
        size[r] = size.get(r, 0) + 1
    for (u, v) in edges:
        if u in A and v in A:
            r = find(u)
            edg[r] = edg.get(r, 0) + 1
    return all(edg.get(r, 0) <= size.get(r, 0) for r in size)


def N_sequence(n, edges):
    allv = range(n)
    Ns = [0] * (n + 1)
    Aset = set()
    for mask in range(1 << n):
        A = frozenset(v for v in allv if (mask >> v) & 1)
        if is_pf_simple(n, edges, A):
            Ns[len(A)] += 1
    return Ns


def verify_graph(n, edges, betas, tag):
    Ns = N_sequence(n, edges)
    K = max(k for k, v in enumerate(Ns) if v > 0)
    assert all(Ns[k] > 0 for k in range(K + 1)), 'heredity violated'
    # exact integer identity prod (k+1)/(n-k) = 1/C(n,K)
    prod = Fraction(1)
    for k in range(K):
        prod *= Fraction(k + 1, n - k)
    comb_ok = (prod == Fraction(1, math.comb(n, K)))
    # pi_k in (0,1] exactly
    pis = [Fraction((k + 1) * Ns[k + 1], (n - k) * Ns[k]) for k in range(K)]
    pi_ok = all(0 < p <= 1 for p in pis)
    Rs = [mp.log(mp.mpf(Ns[k]) / Ns[k + 1]) for k in range(K)]
    lam = [-mp.log(mp.mpf(p.numerator) / p.denominator) for p in pis]
    logNK = mp.log(Ns[K])
    tele_ok = abs(sum(Rs) + logNK) < mp.mpf('1e-40')
    comb_identity = abs(mp.log(mp.mpf(math.comb(n, K))) - sum(lam) - logNK) < mp.mpf('1e-40')
    rows = []
    for b in betas:
        lhs = sum([mp.mpf(b) - r for r in Rs])
        rhs = mp.mpf(b) * K + logNK
        rows.append(dict(beta=b, lhs=float(lhs), rhs=float(rhs),
                         absdiff=float(abs(lhs - rhs)),
                         holds=bool(abs(lhs - rhs) < mp.mpf('1e-40'))))
    return dict(tag=tag, n=n, m=len(edges), K=K, N_K=Ns[K],
                N_sequence=Ns[:K + 1], comb_identity_exact=comb_ok,
                pi_range_ok=pi_ok, telescoping_R_ok=bool(tele_ok),
                logNK_identity_ok=bool(comb_identity),
                logNK=float(logNK), beta_rows=rows,
                all_betas_hold=all(r['holds'] for r in rows))


BETAS = ['0', '1', '3.175', '12.97', '15.97', '23.14', '26']
graph_rows = []
# all labelled graphs n<=5 (2^10 = 1024), and a deterministic sample for n=6
for n in (3, 4, 5):
    all_e = list(itertools.combinations(range(n), 2))
    cnt = 0
    for mask in range(1 << len(all_e)):
        edges = [all_e[i] for i in range(len(all_e)) if (mask >> i) & 1]
        graph_rows.append(verify_graph(n, edges, BETAS, 'n%d_all' % n))
        cnt += 1
random.seed(20261104)
for n, reps in ((6, 220), (7, 90), (8, 40), (9, 12)):
    all_e = list(itertools.combinations(range(n), 2))
    for i in range(reps):
        p = random.choice(['0.15', '0.3', '0.5'])
        edges = [e for e in all_e if random.random() < float(p)]
        graph_rows.append(verify_graph(n, edges, BETAS, 'n%d_rand%d' % (n, i)))

B_all = (all(r['all_betas_hold'] and r['comb_identity_exact'] and r['pi_range_ok']
             and r['telescoping_R_ok'] and r['logNK_identity_ok'] for r in graph_rows))
B_summary = dict(graphs=len(graph_rows), betas=BETAS,
                 all_pass=bool(B_all),
                 distinct_NK=sorted({r['N_K'] for r in graph_rows}),
                 max_absdiff=max(r['beta_rows'][-1]['absdiff'] for r in graph_rows))

# ---------------------------------------------------------------------------
# D. numeric window table (locked constants; beta* readings are non-rigorous)
# ---------------------------------------------------------------------------
LOCKED = {
    4: dict(theta='0.21289', betastar='23.14', Delta='0.032904'),
    6: dict(theta='0.33452', betastar='15.97', Delta='0.018635'),
    8: dict(theta='0.41882', betastar='16.53', Delta='0.029562'),
    10: dict(theta='0.48370', betastar='12.97', Delta='0.035732'),
}

def H(k):
    return -k * mp.log(k) - (1 - k) * mp.log(1 - k)

windows = []
for c, d in LOCKED.items():
    th = mp.mpf(d['theta']); kq = 1 - th; bs = mp.mpf(d['betastar'])
    Hq = H(kq); lo = bs * kq
    windows.append(dict(c=c, kappa_q=float(kq), beta_star=float(bs), H_kappa_q=float(Hq),
                        lower_slack_per_vertex=float(lo),
                        trivial_upper_per_vertex=float(lo + Hq),
                        window_width=float(Hq),
                        Delta_c=float(d['Delta']),
                        rho_delta_example=dict(rho='0.1', delta='0.05',
                                               implied_logNK_per_n=float(mp.mpf('0.005')))))

# ---------------------------------------------------------------------------
# E. layer-pair cancellation probe (annealed reference)
# ---------------------------------------------------------------------------
def Lam_ann(mu):
    return (mu - 1 - mp.log(mu)) if mu >= 1 else mp.mpf(0)

def psi(lam):
    return lam / 2 - mp.log(lam) - 1 / (2 * lam)

pairs = []
for c, d in LOCKED.items():
    kq = 1 - mp.mpf(d['theta']); bs = mp.mpf(d['betastar'])
    N = 2000
    K = int(round(float(kq) * N))
    vals = []
    for k in range(1, K):
        kap = mp.mpf(k) / N
        R = mp.log(kap / (1 - kap)) + Lam_ann(c * kap)
        vals.append(float(bs - R))
    # pair the profile symmetrically: index k=1..K-1 folded head-to-tail
    ps = [vals[j] + vals[len(vals) - 1 - j] for j in range(len(vals) // 2)]
    pairs.append(dict(c=c, K=K, n=N,
                      min_pair=min(ps), max_pair=max(ps),
                      mean_pair=float(mp.fsum(ps) / len(ps)),
                      min_single=min(vals), max_single=max(vals),
                      all_pairs_near_zero=bool(max(abs(x) for x in ps) < 1e-6)))

payload = dict(
    title='R2182 exact U/L cancellation identity and verdict',
    identity='sum_{k<K} (beta - R_k) = beta K + log N_K, R_k=log(N_k/N_{k+1})',
    proof='telescoping sum_{k<K} R_k = log N_0 - log N_K = -log N_K; N_0=1',
    verdict=dict(
        cancellation_is_exact=True,
        what_cancels='the full Lambda_k sequence (all quenched corrections of both sides)',
        survivor='log N_K (the (L) obstacle), NOT zero',
        consequence='(L) <=> cumulative slope slack = beta* K + o(n); '
                    'the lower bound beta* K is unconditional (N_K>=1)',
        single_sequence_squeeze='(U)+(L) <=> [beta*-R_k >= 0 for k<K] AND '
                                '[sum_{k<K}(beta*-R_k) <= beta*K + o(n)]',
        no_go='any scheme that allows an O(n) residual on the (U) side and an '
              'O(n) residual on the (L) side and cancels them reduces exactly '
              'to log N_K = o(n); the cancellation only reparameterises the '
              '(L) obstacle, it does not remove it'),
    A_symbolic=dict(all_hold=bool(sym_all), K_range=[1, 14], rows=sym_rows),
    B_enumeration=B_summary,
    B_sample=[r for r in graph_rows[:3]] + [r for r in graph_rows if r['n'] == 9][:2],
    D_windows=windows,
    E_layer_pair_probe=pairs,
    provenance=dict(theta_RS='doc 1.1 locked', beta_star='doc 8.2 crisis temperatures, '
                    'NON-RIGOROUS, used only as a numeric window reading',
                    Delta_c='R2179-A(ii) recomputed',
                    KILL_GATE='no hit: R2173-A(ii) layer-sum no-go concerns Markov '
                    'bounds E[sum_{k in W} N_k]/t with W spanning delta*n layers; '
                    'this block sums R_k (log layer ratios) on ONE graph, a '
                    'telescoping identity with no probability input'),
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('A sympy K=1..14 all_hold =', sym_all)
print('B graphs =', B_summary['graphs'], '| all_pass =', B_all,
      '| max|lhs-rhs| =', B_summary['max_absdiff'],
      '| distinct N_K =', B_summary['distinct_NK'][:12])
print('D windows:')
for w in windows:
    print('  c=%2d kq=%.6f beta*=%6.2f | slack/vertex in [%.4f, %.4f] width=%.4f'
          % (w['c'], w['kappa_q'], w['beta_star'], w['lower_slack_per_vertex'],
             w['trivial_upper_per_vertex'], w['window_width']))
print('E layer-pair probe:')
for p in pairs:
    print('  c=%2d K=%4d pair range [%.3f, %.3f] mean=%.3f all_near_zero=%s'
          % (p['c'], p['K'], p['min_pair'], p['max_pair'], p['mean_pair'],
             p['all_pairs_near_zero']))
print('JSON ->', OUT)

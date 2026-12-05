# -*- coding: utf-8 -*-
"""R2179: exact closed form of the reference profile, layer-resolved entropy balance,
two-sided deficit sandwich, and the exact 2-dominating first moment.

All constants are recomputed from locked values in the authoritative document
(section 1.1 theta_RS, section 2.3 kappa_q = 1 - theta_RS). No fitted data.

Outputs: decycling_results/finiten/r2179_entropy_balance.json
Log:     logs/r2179_entropy_balance.log   (redirect from shell)
"""
import io
import json
import math
import os
from fractions import Fraction

import sympy as sp
import mpmath as mp

mp.mp.dps = 50

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2179_entropy_balance.json')

# ----------------------------------------------------------------------------
# 0. Symbolic proof of the closed form of pi_ref(f; mu)
# ----------------------------------------------------------------------------
mu, f, q, j = sp.symbols('mu f q j', positive=True)
t = sp.symbols('t', nonnegative=True)

# c_j(f) = j f^{j-1}(1-f) + f^j = Pr[Bin(j,f) >= j-1]; c_0 = c_1 = 1.
# pi_ref = exp(-mu) * sum_{j>=0} mu^j/j! * c_j(f).
# Use a formal exponential generating function with a marker t for j.
#   sum_j (mu t)^j/j! * f^j            = exp(mu t f)
#   sum_{j>=1} (mu t)^j/j! * j f^{j-1}(1-f) = mu t (1-f) exp(mu t f)
# (j=0 term of c_j is 1 = f^0 from the first sum; the second sum starts at j=1,
#  and for j=1 its value (1-f) coincides with the correct c_1 = 1 - f.)
S = sp.exp(-mu) * (sp.exp(mu * t * f) * (1 + mu * t * (1 - f)))
closed = sp.simplify(S.subs(t, 1))
expected = sp.exp(-mu * (1 - f)) * (1 + mu * (1 - f))
sym_identity = sp.simplify(closed - expected) == 0

# independent check: truncate the series as a rational function in f, mu
trunc = sum(sp.Rational(1, 1) * mu**J / sp.factorial(J) *
            (J * f**(J - 1) * (1 - f) + f**J if J >= 1 else sp.Integer(1))
            for J in range(0, 14))
trunc_gap = sp.simplify(sp.expand(sp.exp(-mu) * trunc) - expected)
trunc_leading = sp.series(trunc_gap, mu, 0, 15).removeO()

# Lambda_ref = -log(pi_ref) = x - log(1+x) with x = mu(1-f) = mu*q
x = sp.symbols('x', positive=True)
Lam = x - sp.log(1 + x)
dLam = sp.diff(Lam, x)                 # x/(1+x)
d2Lam = sp.diff(Lam, x, 2)             # 1/(1+x)^2 > 0
sym_derivs = (sp.simplify(dLam - x / (1 + x)) == 0,
              sp.simplify(d2Lam - 1 / (1 + x)**2) == 0)

# ----------------------------------------------------------------------------
# 1. Numerical constants, c = 3,4,6,8,10
# ----------------------------------------------------------------------------
THETA_RS = {3: '0.13480', 4: '0.21289', 6: '0.33452', 8: '0.41882', 10: '0.48370'}


def mpf(s):
    return mp.mpf(s)


def H(kap):
    if kap <= 0 or kap >= 1:
        return mp.mpf(0)
    return -kap * mp.log(kap) - (1 - kap) * mp.log(1 - kap)


def Lam_cap(xx):
    return xx - mp.log(1 + xx)


def psi(lam):
    """exact pseudoforest LD rate, valid lambda >= 1 (doc 6.1)"""
    return lam / 2 - mp.log(lam) - 1 / (2 * lam)


def A_ann(kap, c):
    """(1/n) log E N_{kappa n}; piecewise: subcritical -> H(kappa)."""
    lam = c * kap
    if lam <= 1:
        return H(kap)
    return H(kap) - kap * psi(lam)


def p2(lam):
    """Pr[Bin(k,c/n) >= 2] -> 1 - e^{-lam}(1+lam)"""
    return 1 - mp.e**(-lam) * (1 + lam)


def I_cap(klo, khi, c, a=None):
    """integral of Lambda_cap(a*kappa) d kappa, a=c by default.
    Closed form: a*K^2/2 - [(1+aK)log(1+aK)-aK]/a."""
    a = mp.mpf(c) if a is None else mp.mpf(a)
    def F(K):
        if a == 0:
            return mp.mpf(0)
        return a * K**2 / 2 - ((1 + a * K) * mp.log(1 + a * K) - a * K) / a
    return F(khi) - F(klo)


def solve_a(target, klo, khi, c):
    """find a in (0,c] with integral_{klo}^{khi} Lambda_cap(a*kappa) = target"""
    lo, hi = mp.mpf('1e-9'), mp.mpf(c)
    for _ in range(300):
        mid = (lo + hi) / 2
        if I_cap(klo, khi, c, mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


rows = []
for c, th_s in THETA_RS.items():
    th = mpf(th_s)
    kq = 1 - th
    Hq = H(kq)
    muq = c * kq
    avg_target = Hq / kq
    I_full = I_cap(0, kq, c)
    kc = mp.mpf(1) / c
    I_sub = I_cap(0, kc, c)
    I_super = I_cap(kc, kq, c)
    Delta_full = I_full - Hq
    Delta_free = I_super - Hq
    # constant-q solutions: no-cutoff (average over [0,kq]) and cutoff ([1/c,kq])
    a_nc = solve_a(Hq, 0, kq, c)
    a_c = solve_a(Hq, kc, kq, c)
    f_nc = 1 - a_nc / c
    f_c = 1 - a_c / c
    # document's pointwise top-layer anchor: Lam_cap(mu_q*(1-f)) = Hq/kq
    x0 = mp.findroot(lambda z: z - mp.log(1 + z) - avg_target, mp.mpf('1.3'))
    f_doc = 1 - x0 / muq
    # exact 2-dominating first moment rate, sup over ALL kappa in [0,1]
    # (R2173-A(iii) sums over all layers, not only up to kappa_q)
    grid = [mp.mpf(i) / 4000 for i in range(1, 4000)]
    rates = [A_ann(k, c) + (1 - k) * mp.log(p2(c * k)) for k in grid]
    imax = max(range(len(rates)), key=lambda i: rates[i])
    r_star = rates[imax]
    k_star = grid[imax]
    r_at_kq = A_ann(kq, c) + (1 - kq) * mp.log(p2(c * kq))
    # sensitivity of Delta_free to the locked (5-digit) theta_RS:
    # dDelta_free/dkappa_q = Lam_cap(c*kappa_q) - H'(kappa_q)
    sens = Lam_cap(muq) - mp.log((1 - kq) / kq)
    dtheta_to_flip = abs(Delta_free) / sens
    rows.append(dict(
        c=c, kappa_q=float(kq), H_kappa_q=float(Hq), mu_q=float(muq),
        Lam_cap_mu_q=float(Lam_cap(muq)), Lam_ann_mu_q=float(muq - 1 - mp.log(muq)),
        avg_target=float(avg_target),
        I_cap_full=float(I_full), I_cap_subcritical=float(I_sub),
        I_cap_supercritical=float(I_super),
        Delta_full=float(Delta_full), Delta_free=float(Delta_free),
        overshoot_doc_const_layer=float(kq * Lam_cap(muq)),
        f_const_nocut=float(f_nc), f_const_cut=float(f_c),
        a_const_cut=float(a_c), x0_doc_equation=float(x0),
        f_doc_pointwise=float(f_doc),
        A_kappa_q=float(A_ann(kq, c)),
        p2_mu_q=float(p2(muq)),
        rate_2dom_at_kappa_q=float(r_at_kq),
        rate_2dom_sup=float(r_star), kappa_of_sup=float(k_star),
        dDelta_free_dkappa_q=float(sens),
        delta_theta_RS_needed_to_flip_sign=float(dtheta_to_flip),
        Doc_anchor_check=dict(
            Lam_ref_f0_mu26=float(Lam_cap(mp.mpf('2.6'))),
            Lam_ref_f05_mu26=float(Lam_cap(mp.mpf('1.3'))),
        ) if c == 3 else None,
    ))

# ----------------------------------------------------------------------------
# 2. Independent path: exact finite-n brute force for E[N**_k] = E[N_k] p2^{n-k}
#    (2-dominating filter; internal edges and cross edges are disjoint sets)
# ----------------------------------------------------------------------------

def is_pseudoforest(n, edges, A):
    """A is a set of vertices; check G[A] is a pseudoforest by DSU on edges inside A."""
    par = list(range(n))
    def find(v):
        while par[v] != v:
            par[v] = par[par[v]]
            v = par[v]
        return v
    extra = 0
    for (u, v) in edges:
        if u in A and v in A:
            ru, rv = find(u), find(v)
            if ru == rv:
                extra += 1
            else:
                par[ru] = rv
    return extra <= 1


def brute(n, k, p):
    """exact expectation over G(n,p) of N_k and of N_k^{2dom}, as Fractions."""
    verts = range(n)
    all_edges = [(u, v) for u in range(n) for v in range(u + 1, n)]
    m = len(all_edges)
    subsets = [tuple(s) for s in __import__('itertools').combinations(verts, k)]
    EN = Fraction(0)
    EN2 = Fraction(0)
    for mask in range(1 << m):
        edges = [all_edges[i] for i in range(m) if (mask >> i) & 1]
        w = p**len(edges) * (1 - p)**(m - len(edges))
        for A in subsets:
            if not is_pseudoforest(n, edges, set(A)):
                continue
            EN += w
            ok = True
            for v in verts:
                if v in A:
                    continue
                d = sum(1 for (u, w2) in edges if (u == v and w2 in A) or (w2 == v and u in A))
                if d < 2:
                    ok = False
                    break
            if ok:
                EN2 += w
    q1 = 1 - (1 - p)**k - k * p * (1 - p)**(k - 1)
    return EN, EN2, q1**(n - k)


brute_rows = []
for n, k, pnum, pden in [(4, 2, 1, 2), (5, 3, 1, 2), (5, 3, 3, 4), (6, 3, 1, 2), (6, 4, 2, 3)]:
    p = Fraction(pnum, pden)
    EN, EN2, fac = brute(n, k, p)
    lhs = EN2
    rhs = EN * fac
    brute_rows.append(dict(n=n, k=k, p='%d/%d' % (pnum, pden),
                           E_N_k=str(EN), E_N2dom_k=str(EN2),
                           p2_pow=str(fac), identity_holds=(lhs == rhs),
                           absdiff=float(abs(lhs - rhs))))

# ----------------------------------------------------------------------------
# 3. R2175-A(i) notation audit (symbolic / numeric)
# ----------------------------------------------------------------------------
# pi_k = (k+1)N_{k+1}/((n-k)N_k) is the ADDABLE probability; Lambda_k=-log(pi_k).
# If r_k is declared equal to that expression, then Lambda_k=-log(r_k),
# NOT -log(1-r_k). Check the two candidate identities numerically on a chain.
nk = sp.symbols('nk', positive=True)
# telescoping check with a symbolic sequence N_k
N = sp.Function('N')
k, nn = sp.symbols('k nn', positive=True, integer=True)
pi_k = (k + 1) * N(k + 1) / ((nn - k) * N(k))
# sum_{k=0}^{K-1} log pi_k telescopes to log(N(K) K! (nn-K)!/nn!) = log N_K - log C(nn,K)
telescope_note = 'sum log(pi_k) = log N_{kmax} - log binom(n,kmax)  [exact]'
# hence sum Lambda_k = log binom(n,kmax) - log N_{kmax}; requires Lambda_k = -log pi_k
# whereas -log(1-pi_k) does NOT telescope.

# numeric counterexample to "sum -log(1-pi_k) = log binom - log N":
# construct a legitimate chain from prescribed addable probabilities in (0,1):
# N_{k+1} = pi_k (n-k) N_k / (k+1), N_0 = 1.
nval, K = 5, 4
pis_val = [sp.Rational(99, 100), sp.Rational(9, 10), sp.Rational(3, 5), sp.Rational(3, 10)]
Nv = [sp.Integer(1)]
for kk in range(K):
    Nv.append(sp.simplify(pis_val[kk] * (nval - kk) * Nv[kk] / (kk + 1)))
pis = [sp.simplify((kk + 1) * Nv[kk + 1] / ((nval - kk) * Nv[kk])) for kk in range(K)]
sumA = sum(-sp.log(p) for p in pis)             # correct Lambda
sumB = sum(-sp.log(1 - p) for p in pis)         # R2175-A(i) as written
target = sp.log(sp.binomial(nval, K)) - sp.log(Nv[K])
audit = dict(pi_values=[str(p) for p in pis],
             N_chain=[str(v) for v in Nv],
             sum_minus_log_pi=float(sp.N(sumA, 20)),
             sum_minus_log_1_minus_pi=float(sp.N(sumB, 20)),
             log_binom_minus_log_NK=float(sp.N(target, 20)),
             correct_identity_holds=bool(sp.simplify(sumA - target) == 0),
             as_written_identity_holds=bool(sp.simplify(sumB - target) == 0),
             note=telescope_note)

# ----------------------------------------------------------------------------
payload = dict(
    title='R2179 exact reference-profile closed form and layer-resolved entropy balance',
    symbolic=dict(
        pi_ref_closed_form='exp(-mu*(1-f)) * (1 + mu*(1-f))',
        pi_ref_equals_cap_at_effective_fugacity=True,
        Lambda_ref='x - log(1+x), x = mu*(1-f)',
        sym_identity=bool(sym_identity),
        dLambda_dx=str(dLam), d2Lambda_dx=str(d2Lam),
        derivative_checks=list(map(bool, sym_derivs)),
        truncated_series_residual_leading_order=str(sp.simplify(trunc_leading)),
        c_j_meaning='Pr[Bin(j,f) >= j-1] = j*f^(j-1)*(1-f) + f^j',
    ),
    c_table=rows,
    brute_force_2dom=brute_rows,
    r2175_notation_audit=audit,
    provenance=dict(
        theta_RS='doc 1.1 locked table', kappa_q='1 - theta_RS (doc 2.3)',
        A_kappa='H(kappa) - kappa*psi(c*kappa), psi=lambda/2-log(lambda)-1/(2lambda), doc 6.1',
        p2='1 - exp(-lam)(1+lam)',
        no_fitted_data=True,
    ),
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('sym_identity =', sym_identity, '| derivative_checks =', sym_derivs)
print('truncated residual leading order:', sp.simplify(trunc_leading))
print('')
for r in rows:
    print('c=%2d kq=%.6f Hq=%.6f muq=%.6f | I_full=%.6f I_super=%.6f '
          'D_full=%.6f D_free=%.6f | f_nocut=%.4f f_cut=%.4f f_doc=%.4f '
          '| sup_rate_2dom=%.6f @kap=%.4f rate@kq=%.6f'
          % (r['c'], r['kappa_q'], r['H_kappa_q'], r['mu_q'], r['I_cap_full'],
             r['I_cap_supercritical'], r['Delta_full'], r['Delta_free'],
             r['f_const_nocut'], r['f_const_cut'], r['f_doc_pointwise'],
             r['rate_2dom_sup'], r['kappa_of_sup'], r['rate_2dom_at_kappa_q']))
print('')
print('doc anchors (mu=2.6): Lam_ref(0)=%.6f [doc 1.3191], Lam_ref(0.5)=%.6f [doc 0.4671]'
      % (rows[0]['Doc_anchor_check']['Lam_ref_f0_mu26'],
         rows[0]['Doc_anchor_check']['Lam_ref_f05_mu26']))
print('brute force:')
for b in brute_rows:
    print('  n=%d k=%d p=%s identity=%s absdiff=%.3g'
          % (b['n'], b['k'], b['p'], b['identity_holds'], b['absdiff']))
print('R2175-A notation audit:', audit)
print('JSON ->', OUT)

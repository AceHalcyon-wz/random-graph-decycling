# -*- coding: utf-8 -*-
"""R2409-A: variational (Legendre-Fenchel) theory of the layer shadow measure.

P1a domain: finite simple graphs, exact integral pseudoforest counts N_k,
rational fugacity lambda; no surrogate gauge, no cavity input in the chain.

Notation (R2407-A): mu_k = N_k/binom(n,k); nu_n(j) = mu_j - mu_{j+1} >= 0;
sum_j nu_n(j) = 1; nu_n(K) = mu_K = N_K/binom(n,K); K = k_max.
p = lambda/(1+lambda); q_k = binom(n,k) p^k (1-p)^(n-k) = Pr[Bin(n,p)=k];
B_{n,p}(j) = sum_{k<=j} q_k = Pr[Bin(n,p) <= j].
L_n = (1/n) log (Z/(N_K lambda^K)), U_n = (1/n) log ((1+lambda)^n / Z),
Z = sum_k N_k lambda^k, Sigma_n = log(1+lambda) - (K/n) log lambda.

Statements certified (each independently checkable):

 S1  EXACT IDENTITIES (finite n, Fraction):
     Pr_p[G[A] pf] = sum_k mu_k q_k = sum_j nu_n(j) B_{n,p}(j);
     exp(n(L_n+U_n)) = 1/(mu_K q_K)  (single-scalar collapse, R2407-A).
 S2  Define Lam_{n,k} = -(1/n) log q_k, s_{n,k} = -(1/n) log mu_k,
     G_n(k) = Lam_{n,k} + s_{n,k}. Then Pr = sum_{k<=K} exp(-n G_n(k)), so
     UNCONDITIONALLY (no LDP needed):
        0 <= min_k G_n(k) - U_n <= log(K+1)/n.
 S3  LEGENDRE EXCESS IDENTITY (unconditional):
        L_n = G_n(K) - min_k G_n(k) + eps_n,  0 <= eps_n <= log(K+1)/n.
     Hence L_n >= 0 is exactly the endpoint excess over the global minimum.
 S4  RATE LIMIT: Lam_{n,kappa n} -> D(kappa||p) = Sigma_inf - H(kappa), with
     D(x||p) = x log(x/p)+(1-x) log((1-x)/(1-p)); Stirling error O(log n/n).
 S5  UNCONDITIONAL TWO-SIDED SANDWICH (upper phase p > kappa):
        Sigma_n - H(kappa) + o(1) <= U_n <= Sigma_n + o(1),
        0 <= L_n <= H(kappa) + o(1).
     Proof: Pr <= B_{n,p}(K) (mu_k<=1) and Pr >= N_K p^K (1-p)^(n-K) >= q_K
     times N_K... combined with exp(n(L_n+U_n)) = 1/(mu_K q_K).
     The entire GAP-11 uncertainty is an additive H(kappa) window.
 S6  TRUNCATION-DEPTH NO-GO: Pr_p[pf] = (1-p)^{n-K} P(p) with P(1)=N_K>0,
     a zero of order EXACTLY n-K = Theta(n) at p=1. Any fixed-depth
     Bonferroni / Janson / container truncation S_d(p) has S_d(1) =
     sum_{|T|<=d}(-1)^{|T|}, a constant independent of lambda; hence
     -log S_d/n stays O(1/n) while U_n ~ (1-kappa) log(1/(1-p)) diverges.
     Required depth >= n-K. Explicit divergence witnesses.
 S7  UNIQUE MINIMAL NONNEGATIVE COMPRESSION: {B_{n,p}(j)}_{j=0..K} is
     linearly independent (lower triangular in the basis {p^k(1-p)^(n-k)}
     with diagonal binom(n,j)); hence nu_n is the UNIQUE (K+1)-term
     nonnegative compression of the 2^n-term inclusion-exclusion.
 S8  KRUSKAL-KATONA UPPER-SHADOW (exact finite-n inequality, new tool):
     N_{k+1} <= binom(x_k,k+1) with binom(x_k,k)=N_k, x_k in [k,n];
     iterate from k_0 to bound N_K unconditionally; measure the rate gap.
 S9  EDGE-SIDE VARIATIONAL TWIN (cross-model bridge): LS_G(w) = sum_j
     tilde_eta_j B_{m,q}(j) and -(1/m)log LS_G = min_j [tilde_Lam + tilde_s]
     + O(log m/m): the SAME Legendre functional on the edge grading.
     The measures themselves are NOT identifiable from the Laplacian
     spectrum (R2369-A(v) cospectral pair, exact rational witnesses).
 S10 SHARPER BOTTLENECK: pointwise unconditional
     0 <= s_{n,k} - s_{n,K} <= H(kappa) + O(log n/n) for every k<=K;
     minimizer argmin G_n controls L_n; (L) <=> s_{n,K} -> H(kappa).

Gates: sympy symbolic residual 0; exact Fraction; full 2^n / 2^m subset
enumeration with two independent engines; mpmath dps=60; NumPy log-sum-exp;
SciPy brentq for real-binomial inversion; discriminating control set
(1 correct accepted, >=8 wrong rejected); counterexample-hunter
(p -> 1, forest degeneracy, n=1, K=0, kappa=1, lambda=1, K=n).
Floats are screening only; no cavity/physical numbers enter the chain.
"""
import io
import json
import math
import os
import sys
from fractions import Fraction as F

import numpy as np
import sympy as sp
from scipy.optimize import brentq
from scipy.special import gammaln
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2407"))
from kleitman_shadow_bound import (pf_spectrum_dsu, pf_spectrum_rank,  # noqa: E402
                                  er_edges, binom_int, H)
from bigraded_shadow_interface import (vertex_spectrum, edge_spectrum,  # noqa: E402
                                       shadow as dual_shadow, G1, G2)

ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2409_variational_shadow.json")

LAMBDAS = [F(1), F(2), F(5), F(20)]
mp.mp.dps = 60


# --------------------------------------------------------------- exact core
def mu_nu_K(N, n):
    K = max(k for k in range(n + 1) if N[k] > 0)
    mu = [F(N[k], binom_int(n, k)) for k in range(K + 1)]
    nu = [mu[j] - (mu[j + 1] if j + 1 <= K else F(0)) for j in range(K + 1)]
    return mu, nu, K


def q_rational(n, k, p):
    return F(binom_int(n, k)) * p ** k * (1 - p) ** (n - k)


def B_rational(n, j, p):
    return sum(q_rational(n, k, p) for k in range(j + 1))


def mpf_of(fr):
    return mp.mpf(fr.numerator) / mp.mpf(fr.denominator)


def exact_carrier(n, N, lam):
    """Exact rationals + high-precision logs for one (G, lambda)."""
    p = lam / (1 + lam)
    mu, nu, K = mu_nu_K(N, n)
    q = [q_rational(n, k, p) for k in range(n + 1)]

    Pr_mu = sum(mu[k] * q[k] for k in range(K + 1))
    Pr_direct = sum(F(N[k]) * p ** k * (1 - p) ** (n - k)
                    for k in range(n + 1))
    Bs = [sum(q[:j + 1]) for j in range(K + 1)]
    Pr_nu = sum(nu[j] * Bs[j] for j in range(K + 1))

    Z = sum(F(N[k]) * lam ** k for k in range(n + 1))
    L_base = Z / (F(N[K]) * lam ** K)          # = exp(n L_n)
    U_base = (1 + lam) ** n / Z                # = exp(n U_n)
    collapse = L_base * U_base * (mu[K] * q[K])

    Lam = [-mp.log(mpf_of(q[k])) / n for k in range(K + 1)]
    s = [-mp.log(mpf_of(mu[k])) / n for k in range(K + 1)]
    G = [Lam[k] + s[k] for k in range(K + 1)]
    gmin = min(G)
    U_n = mp.log(mpf_of(U_base)) / n
    L_n = mp.log(mpf_of(L_base)) / n

    gap2 = gmin - U_n                       # in [0, log(K+1)/n]
    gap3 = L_n - (G[K] - gmin)              # in [0, log(K+1)/n]
    Hk = H(K / n)
    Sigma_n = float(mp.log(mpf_of(1 + lam)) - mp.mpf(K) / n * mp.log(mpf_of(lam)))
    # S5 sandwich: lower uses Pr <= B_{n,p}(K); upper uses L_n>=0 and
    # N_K>=1 -> U_n <= Sigma_n.
    lower_LamB = -mp.log(mpf_of(Bs[K])) / n
    lam_star = (K / n) / (1 - K / n) if K < n else float("inf")
    upper_phase = float(lam) >= lam_star - 1e-12

    # ---- exact finite-n two-phase inequality (unconditional)
    # U_n >= -(1/n)log B_{n,p}(K) and
    # L_n <= s_{n,K} + (1/n) log (B_{n,p}(K)/q_{n,K}).
    logBK_over_qK = mp.log(mpf_of(Bs[K]) / mpf_of(q[K])) / n
    L_exact_bound = s[K] + logBK_over_qK
    S5_exact = bool(float(L_n) <= float(L_exact_bound) + 1e-12 and
                    float(U_n) >= float(lower_LamB) - 1e-12)

    # ---- S11: window narrowing.  Exact terms of L_n:
    #   L_base = sum_j (nu_j/nu_K) (B_j/q_K).
    terms = [nu[j] / mu[K] * Bs[j] / q[K] for j in range(K + 1)]
    L_base_check = sum(terms)
    Deltas = [(mp.log(mpf_of(Bs[K]) / mpf_of(Bs[j]))) / n
              for j in range(K + 1)]
    log_binom_nK = mp.log(mp.mpf(binom_int(n, K))) / n
    thresh = log_binom_nK + 3 * math.log(n + 1) / n
    jc = max([j for j in range(K) if Deltas[j] > thresh], default=-1)
    trunc = sum(terms[jc + 1:])
    L_trunc = mp.log(mpf_of(trunc)) / n if trunc > 0 else mp.mpf(0)
    window_err = float(L_n - L_trunc)
    width = K - jc
    pred_width = (Hk / math.log(float(lam) / lam_star) * n
                  if upper_phase and math.isfinite(lam_star) and
                  float(lam) / lam_star > 1.1 else None)
    return {
        "K": K, "kappa": K / n,
        "S1_prob_mu": bool(Pr_mu == Pr_direct),
        "S1_prob_nu": bool(Pr_nu == Pr_direct),
        "S1_collapse": bool(collapse == 1),
        "S2_gap": float(gap2), "S2_bound": math.log(K + 1) / n,
        "S2_ok": bool(-1e-12 <= gap2 <= math.log(K + 1) / n + 1e-12),
        "S3_gap": float(gap3),
        "S3_ok": bool(-1e-12 <= gap3 <= math.log(K + 1) / n + 1e-12),
        "U_n": float(U_n), "L_n": float(L_n),
        "minG": float(gmin), "GK": float(G[K]), "maxG": float(max(G)),
        "s_nK": float(s[K]), "H_kappa": Hk,
        "S5_sK_le_H": bool(float(s[K]) <= Hk + 1e-9),
        "S5_L_le_H_upper_phase": bool((not upper_phase) or
                                      float(L_n) <= Hk + 3 * math.log(n + 1) / n),
        "S5_U_ge_LamB": bool(float(U_n) >= float(lower_LamB) - 1e-12),
        "S5_U_le_Sigma": bool(float(U_n) <= Sigma_n + 1e-9),
        "S5_exact_two_phase": S5_exact,
        "S5_upper_phase": bool(upper_phase),
        "lambda_star": lam_star,
        "L_exact_bound": float(L_exact_bound),
        "log_BK_over_qK_over_n": float(logBK_over_qK),
        "S5_lower": Sigma_n - Hk, "S5_upper": Sigma_n,
        "S11_L_base_check": bool(L_base_check == L_base),
        "S11_jc": jc, "S11_width": width,
        "S11_pred_width": pred_width,
        "S11_window_err": window_err,
        "S11_window_ok": bool(0 <= window_err <= 0.02),
        "S10_pointwise_max": float(max(s)) - float(s[K]),
        "S10_ok": bool(0 <= float(max(s)) - float(s[K]) <= Hk + 1e-9 or
                       float(max(s)) - float(s[K]) <= 1e-9),
        "Lam_nK": float(Lam[K]), "q_K": str(q[K]),
        "Sigma_n": Sigma_n, "lambda": str(lam),
        "nu": [str(x) for x in nu],
    }


# ------------------------------------------------------------ symbolic gates
def symbolic_gates():
    p = sp.symbols("p", positive=True)
    n, K = 6, 4
    Bs = [sp.expand(sum(sp.binomial(n, k) * p ** k * (1 - p) ** (n - k)
                        for k in range(j + 1))) for j in range(K + 1)]
    coeff = sp.Matrix([[sp.expand(B).coeff(p, i) for B in Bs]
                       for i in range(n + 1)])
    rank = coeff.rank()
    nus = sp.symbols("v0:5")
    mu = [sum(nus[j] for j in range(k, K + 1)) for k in range(K + 1)]
    Zpoly = sp.expand(sum(sp.binomial(n, k) * mu[k] * p ** k *
                          (1 - p) ** (n - k) for k in range(K + 1)))
    Shp = sp.expand(sum(nus[j] * Bs[j] for j in range(K + 1)))
    r1 = sp.cancel(Zpoly - Shp)
    # vanishing order of p^K (1-p)^{n-K} at p=1 in t = 1-p
    t = sp.symbols("t")
    poly = sp.Poly(((1 - t) ** K) * (t ** (n - K)), t)
    min_deg = min(m[0] for m in poly.monoms())
    return {"B_matrix_rank": int(rank), "B_rank_expected": K + 1,
            "S1_symbolic_residual": str(r1),
            "S6_vanishing_order": min_deg, "S6_expected": n - K,
            "all_ok": bool(rank == K + 1 and r1 == 0 and min_deg == n - K)}


# ------------------------------------------------------------ KK upper shadow
def logbinom_real(x, k):
    return gammaln(x + 1) - gammaln(k + 1) - gammaln(x - k + 1)


def kk_step(count, k, n):
    """KK upper shadow: N_{k+1} <= binom(x,k+1), binom(x,k)=N_k."""
    if count <= 0 or k >= n:
        return 0.0, float(k)
    target = math.log(count)
    lo, hi = float(k), float(n + 5)
    if logbinom_real(lo, k) > target + 1e-9:
        return 0.0, lo
    x = (hi if logbinom_real(hi, k) < target else
         brentq(lambda z: logbinom_real(z, k) - target, lo, hi,
                xtol=1e-11, rtol=1e-14))
    return (math.exp(logbinom_real(x, k + 1)) if k + 1 <= x else 0.0), x


def kk_propagation(N, n, k0):
    K = max(k for k in range(n + 1) if N[k] > 0)
    cur = float(N[k0])
    xs = []
    for k in range(k0, K):
        if cur <= 1.0:
            cur = 1.0
            break
        cur, x = kk_step(cur, k, n)
        xs.append(x)
    return {"k0": k0, "K": K, "N_K_true": N[K], "N_K_KK": cur,
            "ratio": cur / max(N[K], 1),
            "rate_gap": (math.log(max(cur, 1.0)) - math.log(max(N[K], 1))) / n,
            "x_last": xs[-1] if xs else None}


# ------------------------------------------------------------ edge twin S9
def edge_twin(n, edges, w):
    m = len(edges)
    I = edge_spectrum(n, m, edges)
    eta, Ke, _ = dual_shadow(I, m)
    q = w / (1 + w)
    Bs = [B_rational(m, j, q) for j in range(Ke + 1)]
    LS = sum(eta[j] * Bs[j] for j in range(Ke + 1))
    LS_direct = sum(F(I[j]) * q ** j * (1 - q) ** (m - j)
                    for j in range(m + 1))
    Lamb = [-mp.log(mpf_of(Bs[j])) / m if Bs[j] > 0 else mp.inf
            for j in range(Ke + 1)]
    s = [-mp.log(mpf_of(eta[j])) / m if eta[j] > 0 else mp.inf
         for j in range(Ke + 1)]
    Fj = [Lamb[j] + s[j] for j in range(Ke + 1)]
    neglog = -mp.log(mpf_of(LS)) / m
    gap = float(min(Fj) - neglog)
    return {"m": m, "K_edge": Ke, "LS_identity": bool(LS == LS_direct),
            "neg_log_LS": float(neglog), "minF": float(min(Fj)),
            "gap": gap, "bound": math.log(Ke + 1) / m,
            "S9_ok": bool(-1e-12 <= gap <= math.log(Ke + 1) / m + 1e-12),
            "eta": [str(x) for x in eta]}


# --------------------------------------------------------------- controls
def controls(n, edges, lam, sym_ok):
    N = pf_spectrum_dsu(n, edges)
    c = exact_carrier(n, N, lam)
    mu, nu, K = mu_nu_K(N, n)
    p = lam / (1 + lam)
    out = {}
    out["accept_correct_S1_S2_S3_S5_S10_S11"] = bool(
        c["S1_prob_mu"] and c["S1_prob_nu"] and c["S1_collapse"] and
        c["S2_ok"] and c["S3_ok"] and c["S5_sK_le_H"] and
        c["S5_L_le_H_upper_phase"] and c["S5_U_ge_LamB"] and
        c["S5_U_le_Sigma"] and c["S5_exact_two_phase"] and
        c["S11_L_base_check"] and c["S11_window_ok"])
    out["reject_U_equals_maxG"] = bool(
        abs(c["U_n"] - c["maxG"]) < 0.02)
    out["reject_L_negative"] = bool(c["L_n"] < -1e-9)
    out["reject_nu_negative"] = bool(any(x < 0 for x in nu))
    out["reject_sK_exceeds_H"] = bool(c["s_nK"] > c["H_kappa"] + 1e-9)
    out["reject_B_dependent"] = bool(not sym_ok)
    out["reject_collapse_uses_B_not_q"] = bool(
        mu[K] * B_rational(n, K, p) == mu[K] * q_rational(n, K, p))
    out["reject_U_less_than_lower_sandwich"] = bool(
        c["S5_upper_phase"] and c["U_n"] < c["S5_lower"] - 0.02)
    out["reject_L_exceeds_exact_bound"] = bool(
        c["L_n"] > c["L_exact_bound"] + 1e-9)
    out["reject_window_error_negative"] = bool(c["S11_window_err"] < -1e-9)
    return out


def main():
    res = {"symbolic": symbolic_gates(), "instances": [], "controls": [],
           "edge_twin": [], "kk": [], "boundary": [], "rate": [],
           "truncation": [], "summary": {}}
    sym_ok = res["symbolic"]["all_ok"]

    named = {
        "K4": (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        "K33": (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        "bowtie": (5, [(0, 1), (1, 2), (0, 2), (2, 3), (2, 4), (3, 4)]),
        "Petersen": (10, [(i, (i + 1) % 5) for i in range(5)] +
                     [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
                     [(i, 5 + i) for i in range(5)]),
    }
    insts = [(k, v[0], v[1]) for k, v in named.items()]
    for n in (8, 10, 12, 14, 16):
        for c0 in (3, 4):
            for s in (1, 2):
                insts.append((f"ER_n{n}_c{c0}_s{s}", n,
                              er_edges(n, c0, 4000 * n + 41 * s)))

    for name, n, edges in insts:
        N1 = pf_spectrum_dsu(n, edges)
        N2 = pf_spectrum_rank(n, edges)
        assert N1 == N2, "engine mismatch " + name
        rec = {"name": name, "n": n, "m": len(edges), "lam": []}
        for lam in LAMBDAS:
            rec["lam"].append(exact_carrier(n, N1, lam))
        res["instances"].append(rec)
        K = max(k for k in range(n + 1) if N1[k] > 0)
        for k0 in (max(1, K // 2), max(1, K - 3), max(1, K - 1)):
            kp = kk_propagation(N1, n, k0)
            kp["instance"] = name
            res["kk"].append(kp)
        for lam in (F(2), F(20)):
            res["controls"].append({"instance": name, "lambda": str(lam),
                                    **controls(n, edges, lam, sym_ok)})
        # S6 explicit divergence witness
        p = F(20, 21)
        order = n - K
        S2_at_1 = sum((-1) ** (j + 1) * math.comb(n, j) for j in range(3))
        res["truncation"].append({
            "instance": name, "n": n, "K": K,
            "order_at_p1": order, "required_depth": order,
            "depth2_value_at_p1_lambda_independent": S2_at_1,
            "U_n_lambda20": rec["lam"][-1]["U_n"],
            "Sigma_n_lambda20": rec["lam"][-1]["Sigma_n"],
            "gap_to_Sigma": rec["lam"][-1]["Sigma_n"] -
                            rec["lam"][-1]["U_n"],
        })

    for name, n, edges in (("G1", 6, G1), ("G2", 6, G2),
                           ("K4", 4, named["K4"][1]),
                           ("bowtie", 5, named["bowtie"][1])):
        e = edge_twin(n, edges, F(1))
        e["instance"] = name
        res["edge_twin"].append(e)

    # counterexample hunter / boundary
    for name, n, edges in (("empty3", 3, []), ("single", 1, []),
                           ("edge2", 2, [(0, 1)]),
                           ("treeP5", 5, [(i, i + 1) for i in range(4)]),
                           ("C3", 3, [(0, 1), (1, 2), (0, 2)]),
                           ("K5", 5, [(i, j) for i in range(5)
                                      for j in range(i + 1, 5)])):
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n + 1) if N[k] > 0)
        r = {"name": name, "n": n, "K": K, "kappa": K / n, "lam": []}
        for lam in (F(1), F(2), F(20)):
            c = exact_carrier(n, N, lam)
            r["lam"].append({"lambda": str(lam),
                             "S1": c["S1_prob_mu"] and c["S1_prob_nu"] and
                                   c["S1_collapse"],
                             "S2": c["S2_ok"], "S3": c["S3_ok"],
                             "S5": c["S5_sK_le_H"] and
                                   c["S5_L_le_H_upper_phase"] and
                                   c["S5_exact_two_phase"] and
                                   c["S5_U_ge_LamB"] and c["S5_U_le_Sigma"],
                             "S11": c["S11_L_base_check"] and
                                    c["S11_window_ok"],
                             "L_n": c["L_n"], "U_n": c["U_n"]})
        res["boundary"].append(r)

    # S4 rate calibration: -(1/n) log q_{n,K} -> D(kappa||p)
    kappa = 0.865201
    for lam in (2.0, 5.0, 20.0, 429338.0):
        p = lam / (1 + lam)
        D = kappa * math.log(kappa / p) + (1 - kappa) * math.log(
            (1 - kappa) / (1 - p))
        row = {"lambda": lam, "D_kappa_p": D, "vals": {}}
        for n in (200, 1000, 5000, 20000):
            K = int(round(kappa * n))
            logq = (gammaln(n + 1) - gammaln(K + 1) - gammaln(n - K + 1) +
                    K * math.log(p) + (n - K) * math.log1p(-p))
            row["vals"][str(n)] = -logq / n
        res["rate"].append(row)

    pts = [c for r in res["instances"] for c in r["lam"]]
    ckeys = [k for k in res["controls"][0] if k.startswith("reject_")]
    allc = all(x["accept_correct_S1_S2_S3_S5_S10_S11"] and
               all(not x[k] for k in ckeys) for x in res["controls"])
    up = [c for c in pts if c["S5_upper_phase"]]
    lo = [c for c in pts if not c["S5_upper_phase"]]
    res["phase_controls"] = {
        "upper_phase_points": len(up), "lower_phase_points": len(lo),
        "upper_phase_L_le_H_pass": sum(c["S5_L_le_H_upper_phase"] for c in up),
        "lower_phase_violations_of_H": sum(
            c["L_n"] > c["H_kappa"] + 0.05 for c in lo),
        "reject_depth2_sufficient_universally": bool(
            max(t["required_depth"] for t in res["truncation"]) <= 2),
        "reject_phase_universal_claim": bool(
            all(c["L_n"] <= c["H_kappa"] + 0.05 for c in lo)),
    }
    res["summary"] = {
        "instances": len(res["instances"]), "exact_points": len(pts),
        "S1_pass": sum(c["S1_prob_mu"] and c["S1_prob_nu"] and c["S1_collapse"]
                       for c in pts),
        "S2_pass": sum(c["S2_ok"] for c in pts),
        "S3_pass": sum(c["S3_ok"] for c in pts),
        "S5_pass": sum(c["S5_sK_le_H"] and c["S5_L_le_H_upper_phase"] and
                       c["S5_exact_two_phase"] and c["S5_U_ge_LamB"] and
                       c["S5_U_le_Sigma"] for c in pts),
        "S10_pass": sum(c["S10_ok"] for c in pts),
        "S11_base_identity_pass": sum(c["S11_L_base_check"] for c in pts),
        "S11_window_pass": sum(c["S11_window_ok"] for c in pts),
        "S11_width_min": min(c["S11_width"] for c in pts),
        "S11_width_max": max(c["S11_width"] for c in pts),
        "S11_window_err_max": max(c["S11_window_err"] for c in pts),
        "symbolic_all_ok": sym_ok,
        "edge_twin_identities": sum(e["LS_identity"] for e in res["edge_twin"]),
        "edge_twin_bounds": sum(e["S9_ok"] for e in res["edge_twin"]),
        "kk_records": len(res["kk"]),
        "kk_bound_valid_all": all(k["N_K_KK"] >= k["N_K_true"] - 1e-6
                                  for k in res["kk"]),
        "kk_rate_gap_min": min(k["rate_gap"] for k in res["kk"]),
        "kk_rate_gap_max": max(k["rate_gap"] for k in res["kk"]),
        "controls_all_discriminating": bool(allc),
        "control_instances": len(res["controls"]),
        "boundary_all": all(all(e["S1"] and e["S2"] and e["S3"] and e["S5"]
                                and e["S11"] for e in r["lam"])
                            for r in res["boundary"]),
        "truncation_min_required_depth": min(t["required_depth"]
                                              for t in res["truncation"]),
        "truncation_max_required_depth": max(t["required_depth"]
                                              for t in res["truncation"]),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res["summary"], ensure_ascii=False))
    print("SYMBOLIC", json.dumps(res["symbolic"], ensure_ascii=False))
    for r in res["rate"]:
        print("RATE lam=%-12.6g D=%.9f n20000=%.9f diff=%.2e" %
              (r["lambda"], r["D_kappa_p"], r["vals"]["20000"],
               abs(r["D_kappa_p"] - r["vals"]["20000"])))
    print("CONTROL0", json.dumps(res["controls"][0], ensure_ascii=False))
    print("KK0", json.dumps(res["kk"][0], ensure_ascii=False))
    print("EDGE", json.dumps(res["edge_twin"][0], ensure_ascii=False))


if __name__ == "__main__":
    main()

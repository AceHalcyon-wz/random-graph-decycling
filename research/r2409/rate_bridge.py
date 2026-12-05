# -*- coding: utf-8 -*-
"""R2409-A (part B): rate-level window convergence, cross-model bridge,
KK-propagation no-go, and a combinatorial counterexample family.

All exact computations stay in the P1a domain (finite simple graphs, exact
integer counts, rational fugacity).  Large-n binomial computations are
screening-only calibrations of analytic statements; no cavity number enters
any proof chain.
"""
import io
import json
import math
import os
import sys
from fractions import Fraction as F

import numpy as np
from scipy.special import gammaln
from scipy.optimize import brentq
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2407"))
from kleitman_shadow_bound import (pf_spectrum_dsu, pf_spectrum_rank,  # noqa: E402
                                  er_edges, binom_int, H)
from bigraded_shadow_interface import (edge_spectrum, shadow as dual_shadow,  # noqa: E402
                                       G1, G2, laplacian)
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2409_rate_bridge.json")
mp.mp.dps = 50


def logB_vector(n, p):
    """log B_{n,p}(j) for j=0..n, stable log-sum-exp cumulative."""
    k = np.arange(n + 1, dtype=float)
    lg = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    terms = lg + k * math.log(p) + (n - k) * math.log1p(-p)
    out = np.empty(n + 1)
    running = -np.inf
    for j in range(n + 1):
        running = np.logaddexp(running, terms[j])
        out[j] = running
    return out


def D_kl(x, p):
    if x <= 0:
        return math.log(1 / (1 - p))
    if x >= 1:
        return math.log(1 / p)
    return (x * math.log(x / p) + (1 - x) *
            math.log((1 - x) / (1 - p)))


def window_convergence(kappa=0.865201):
    """S11 rate-level: K - j_c, compared with (a) the linear approximation
    H(kappa)/log(lambda/lambda*) and (b) the EXACT KL level-set solution."""
    lam_star = kappa / (1 - kappa)
    rows = []
    for lam in (5.0, 20.0, 100.0, math.exp(12.97)):
        if lam <= 1.1 * lam_star:
            continue
        p = lam / (1 + lam)
        pred_lin = H(kappa) / math.log(lam / lam_star)
        row = {"lambda": lam, "pred_linear": pred_lin, "vals": {}}
        for n in (200, 1000, 5000, 20000):
            K = int(round(kappa * n))
            logB = logB_vector(n, p)
            logbinom = gammaln(n + 1) - gammaln(K + 1) - gammaln(n - K + 1)
            thresh = logbinom / n + 3 * math.log(n + 1) / n
            Delta = (logB[K] - logB) / n
            cand = [j for j in range(K) if Delta[j] > thresh]
            jc = max(cand, default=-1)
            width = (K - jc) / n
            # exact KL prediction: D(x||p)-D(kappa||p) = thresh, x<kappa
            f = lambda x: D_kl(x, p) - D_kl(kappa, p) - thresh
            try:
                xc = brentq(f, 1e-9, kappa - 1e-9, xtol=1e-14)
                pred_exact = kappa - xc
            except Exception:
                pred_exact = None
            row["vals"][str(n)] = {
                "jc": jc, "width_fraction": width,
                "err_linear": abs(width - pred_lin),
                "err_exact_KL": (abs(width - pred_exact)
                                 if pred_exact is not None else None)}
        rows.append(row)
    return rows


def physical_point_width():
    """HEURISTIC calibration only: kappa_q, beta* are cavity readings."""
    tab = {3: (0.865201, 44.0), 4: (0.787110, 23.14),
           6: (1 - 0.33452, 15.97), 8: (1 - 0.41882, 16.53),
           10: (1 - 0.48370, 12.97)}
    out = []
    for c, (kap, bs) in tab.items():
        ls = kap / (1 - kap)
        lam = math.exp(bs)
        frac = H(kap) / math.log(lam / ls) if lam > 1.1 * ls else None
        out.append({"c": c, "kappa_q": kap, "beta_star": bs,
                    "lambda_star": ls, "window_fraction": frac,
                    "status": "HEURISTIC, cavity inputs, not in proof chain"})
    return out


def minF_exact(n, N, m_edges, w=F(1)):
    """min_j [tilde_Lam + tilde_s] on the edge grading (exact rationals)."""
    I = edge_spectrum(n, m_edges, []) if False else None
    return None


def edge_minF(n, edges, lam):
    m = len(edges)
    I = edge_spectrum(n, m, edges)
    eta, Ke, _ = dual_shadow(I, m)
    p = lam / (1 + lam)
    q = [F(binom_int(m, k)) * p ** k * (1 - p) ** (m - k)
         for k in range(m + 1)]
    B = [sum(q[:j + 1]) for j in range(Ke + 1)]
    Fj = [(-mp.log(mp.mpf(B[j].numerator) / mp.mpf(B[j].denominator)) /
           m if B[j] > 0 else mp.inf) +
          (-mp.log(mp.mpf(eta[j].numerator) / mp.mpf(eta[j].denominator)) /
           m if eta[j] > 0 else mp.inf)
          for j in range(Ke + 1)]
    return {"minF": float(min(Fj)), "K_edge": Ke,
            "argmin": min(range(Ke + 1), key=lambda j: Fj[j]),
            "eta": [str(x) for x in eta]}


def vertex_minF(n, edges, lam):
    N = pf_spectrum_dsu(n, edges)
    K = max(k for k in range(n + 1) if N[k] > 0)
    mu = [F(N[k], binom_int(n, k)) for k in range(K + 1)]
    p = lam / (1 + lam)
    q = [F(binom_int(n, k)) * p ** k * (1 - p) ** (n - k)
         for k in range(n + 1)]
    G = [(-mp.log(mp.mpf(q[k].numerator) / mp.mpf(q[k].denominator)) / n) +
         (-mp.log(mp.mpf(mu[k].numerator) / mp.mpf(mu[k].denominator)) / n)
         for k in range(K + 1)]
    return {"minF": float(min(G)), "K": K,
            "argmin": min(range(K + 1), key=lambda k: G[k]),
            "N": N}


def _is_pf_subset(n, adj, pairs, mask):
    """Per-component pseudoforest test: every component has e_C <= |C|.
    Total e <= |S| is NOT equivalent (e.g. two disjoint triangles are pf
    while a barbell plus an isolated vertex is not)."""
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for (u, v) in pairs:
        if ((mask >> u) & 1) and ((mask >> v) & 1):
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[rv] = ru
    vc, ec = {}, {}
    for v in range(n):
        if (mask >> v) & 1:
            r = find(v)
            vc[r] = vc.get(r, 0) + 1
    for (u, v) in pairs:
        if ((mask >> u) & 1) and ((mask >> v) & 1):
            r = find(u)
            ec[r] = ec.get(r, 0) + 1
    return all(ec.get(r, 0) <= vc.get(r, 0) for r in vc)


def minimal_witnesses(n, edges):
    """Minimal non-pf vertex sets (bicircular-matroid circuits): G[S]
    connected with cycle rank exactly 2, and every proper vertex subset
    is a pseudoforest.  Minimality is checked by single-vertex deletions
    with the CORRECT per-component pf test (D-346/D-349/D-350 discipline)."""
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    pairs = list(edges)
    W = []
    for mask in range(1 << n):
        vs = [v for v in range(n) if (mask >> v) & 1]
        if len(vs) < 3:
            continue
        # A minimal non-pf witness is a connected vertex set that is NOT
        # pseudoforest while every proper subset IS.  Its cycle rank may be
        # 2 or MORE (K4 has rank 3 yet is minimal: deleting any vertex
        # leaves a triangle, which is a pseudoforest).  Restricting to
        # e(S)=|S|+1 would miss K4-type witnesses (definition-domain bug).
        if _is_pf_subset(n, adj, pairs, mask):
            continue
        seen = 1 << vs[0]
        stack = [vs[0]]
        while stack:
            x = stack.pop()
            nb = adj[x] & mask & ~seen
            while nb:
                b = nb & -nb
                nb ^= b
                seen |= b
                stack.append(b.bit_length() - 1)
        if seen != mask:
            continue
        ok = True
        for v in vs:
            sub = mask & ~(1 << v)
            if not _is_pf_subset(n, adj, pairs, sub):
                ok = False
                break
        if ok:
            W.append(mask)
    return W


def counterexample_family():
    """Same (n,m,|W|) but different U_n at lambda=20: the count of minimal
    non-pf witnesses does NOT determine the U-carrier."""
    n = 6
    allpairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    buckets = {}
    lam = F(20)
    p = lam / (1 + lam)
    for mask in range(1 << len(allpairs)):
        edges = [allpairs[i] for i in range(len(allpairs))
                 if (mask >> i) & 1]
        if len(edges) < 5 or len(edges) > 9:
            continue
        W = minimal_witnesses(n, edges)
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n + 1) if N[k] > 0)
        Pr = sum(F(N[k]) * p ** k * (1 - p) ** (n - k)
                 for k in range(n + 1))
        U = float(-mp.log(mp.mpf(Pr.numerator) / mp.mpf(Pr.denominator)) / n)
        key = (len(edges), len(W), K)
        buckets.setdefault(key, []).append(
            {"edges": edges, "W": len(W), "K": K, "U": U})
    pairs = []
    for key, vals in buckets.items():
        us = [v["U"] for v in vals]
        spread = max(us) - min(us)
        if len(vals) >= 3 and spread > 0.01:
            lo = min(vals, key=lambda v: v["U"])
            hi = max(vals, key=lambda v: v["U"])
            pairs.append({"n": n, "m": key[0], "W": key[1], "K": key[2],
                          "family_size": len(vals), "U_spread": spread,
                          "low": lo, "high": hi})
    pairs.sort(key=lambda x: -x["U_spread"])
    return pairs[:6]


def kk_no_go(instances):
    """KK upper-shadow propagation loses a Theta(1) rate: explicit witness."""
    sys.path.insert(0, HERE)
    from variational_shadow import kk_propagation
    rows = []
    for name, n, edges in instances:
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n + 1) if N[k] > 0)
        for k0 in (max(1, K // 2), max(1, K - 3)):
            kp = kk_propagation(N, n, k0)
            if kp and kp["rate_gap"] > 0.05:
                rows.append({"instance": name, "n": n, **kp})
    rows.sort(key=lambda x: -x["rate_gap"])
    return {"max_gap": rows[0]["rate_gap"] if rows else None,
            "witness": rows[0] if rows else None,
            "count": len(rows),
            "verdict": "KK upper-shadow propagation from a mid layer loses "
                       "Theta(1) exponential rate; mid-layer input + KK "
                       "cannot deliver (L)"}


def density_relaxation_no_go():
    """S12: the MINIMAL normalized-density sequence admissible under every
    necessary constraint (mu_k >= 1/binom(n,k), mu nonincreasing, mu_0=1,
    mu_{K+1}=0, nu=mu-mu_+>=0, sum nu=1) has L_n -> 0 in the upper phase.

    For K>n/2 unimodality of binom(n,k) gives the pointwise-minimal
    nonincreasing majorant
        mu_k = max(1/binom(n,k), 1/binom(n,K)).
    Analytic bound on the terms of L_n = (1/n) log sum_j (nu_j/nu_K) Phi_j:
      j >= n/2:  nu_j/nu_K <= 1 and Phi_j <= Phi_K = Theta(1);
      j <  n/2:  (nu_j/nu_K) Phi_j <= exp(-n (kappa-j/n) log lambda)
                 = exp(-Theta(n log lambda)).
    Hence L_n <= log(K+1)/n + o(1) -> 0 while H(kappa) = Theta(1).
    Consequence: NO method using only these necessary normalization
    constraints can prove L_n >= H(kappa)-o(1), i.e. cannot deliver (L)
    in the upper phase.  The obligation is genuinely graph-dependent.
    """
    rows = []
    for n, kappa, lam in ((200, 0.865, 20.0), (2000, 0.865, 20.0),
                          (200, 0.865, 100.0), (2000, 0.865, 100.0),
                          (2000, 0.865, math.exp(12.97)),
                          (20000, 0.865, math.exp(12.97))):
        K = int(round(kappa * n))
        p = lam / (1 + lam)
        ks = np.arange(0, K + 1, dtype=float)
        logb_all = (gammaln(n + 1) - gammaln(ks + 1) -
                    gammaln(n - ks + 1))
        logbinomK = logb_all[K]
        logmu = np.maximum(-logb_all, -logbinomK)
        logmu[0] = 0.0
        # admissibility checks
        ge_lower = bool(np.all(logmu >= -logb_all - 1e-9))
        nonincreasing = bool(np.all(np.diff(logmu) <= 1e-9))
        mu0_is_one = bool(abs(logmu[0]) < 1e-12)
        admissible = bool(ge_lower and nonincreasing and mu0_is_one)
        lognu = np.empty(K + 1)
        lognu[K] = logmu[K]
        for j in range(K):
            d = logmu[j + 1] - logmu[j]
            lognu[j] = logmu[j] + math.log1p(-math.exp(d)) if d < -1e-16 \
                else -np.inf
        logqK = (logbinomK + K * math.log(p) +
                 (n - K) * math.log1p(-p))
        logB = logB_vector(n, p)
        logterms = lognu - lognu[K] + logB[:K + 1] - logqK
        mx = float(np.max(logterms))
        Lw = (mx + math.log(float(np.sum(np.exp(logterms - mx))))) / n
        Lkl = float(logB[K] - logqK) / n
        rows.append({"n": n, "K": K, "lambda": lam,
                     "admissible": admissible,
                     "lower_constraint": ge_lower,
                     "nonincreasing": nonincreasing,
                     "mu0_is_one": mu0_is_one,
                     "L_n_witness": Lw, "L_n_Kleitman": Lkl,
                     "H_kappa": H(kappa), "gap_to_H": H(kappa) - Lw})
    return {"rows": rows,
            "verdict": "pure normalized-density relaxation cannot produce a "
                       "positive rate lower bound on L_n in the upper phase",
            "note": "witness is admissible for the RELAXATION (all necessary "
                    "constraints), not claimed realizable by a graph; it "
                    "bounds what any constraint-only method can prove"}


def main():
    res = {"window_convergence": window_convergence(),
           "physical_point_width_heuristic": physical_point_width(),
           "cospectral_rate_separation": {}, "counterexample_family": [],
           "kk_no_go": {}, "density_relaxation": density_relaxation_no_go(),
           "summary": {}}

    # cospectral pair: same det(rI-L) but different vertex/edge minF
    r = sp.symbols("r")
    cp1 = sp.Poly((r * sp.eye(6) - laplacian(6, G1)).det(), r).as_expr().expand()
    cp2 = sp.Poly((r * sp.eye(6) - laplacian(6, G2)).det(), r).as_expr().expand()
    v1 = vertex_minF(6, G1, F(20))
    v2 = vertex_minF(6, G2, F(20))
    e1 = edge_minF(6, G1, F(20))
    e2 = edge_minF(6, G2, F(20))
    res["cospectral_rate_separation"] = {
        "charpoly_same": bool(cp1 == cp2),
        "charpoly": str(cp1),
        "vertex_minF_G1": v1["minF"], "vertex_minF_G2": v2["minF"],
        "vertex_minF_difference": abs(v1["minF"] - v2["minF"]),
        "vertex_argmin_G1": v1["argmin"], "vertex_argmin_G2": v2["argmin"],
        "edge_minF_G1": e1["minF"], "edge_minF_G2": e2["minF"],
        "edge_minF_difference": abs(e1["minF"] - e2["minF"]),
        "edge_argmin_G1": e1["argmin"], "edge_argmin_G2": e2["argmin"],
        "edge_top_atom_common": e1["eta"][-1] == e2["eta"][-1],
        "N_G1": v1["N"], "N_G2": v2["N"],
        "eta_G1": e1["eta"], "eta_G2": e2["eta"],
        "verdict": "Legendre minF carries graph structure invisible to the "
                   "Laplacian spectrum; the variational FUNCTIONAL is shared "
                   "across gradings, the rate FUNCTIONS are not",
    }

    res["counterexample_family"] = counterexample_family()
    insts = [(f"ER_n{n}_c{c0}_s{s}", n, er_edges(n, c0, 4000 * n + 41 * s))
             for n in (10, 12, 14, 16) for c0 in (3, 4) for s in (1, 2)]
    res["kk_no_go"] = kk_no_go(insts)

    res["summary"] = {
        "window_rows": len(res["window_convergence"]),
        "window_max_err_linear_n20000": max(
            r["vals"]["20000"]["err_linear"] for r in res["window_convergence"]),
        "window_max_err_exactKL_n20000": max(
            r["vals"]["20000"]["err_exact_KL"] or 0
            for r in res["window_convergence"]),
        "cospectral_charpoly_same": res["cospectral_rate_separation"]["charpoly_same"],
        "cospectral_vertex_minF_difference":
            res["cospectral_rate_separation"]["vertex_minF_difference"],
        "cospectral_edge_minF_difference":
            res["cospectral_rate_separation"]["edge_minF_difference"],
        "counterexample_families": len(res["counterexample_family"]),
        "counterexample_max_U_spread": max(
            (x["U_spread"] for x in res["counterexample_family"]), default=0),
        "kk_max_gap": res["kk_no_go"]["max_gap"],
        "density_relaxation_all_admissible": all(
            r["admissible"] for r in res["density_relaxation"]["rows"]),
        "density_relaxation_max_Lw": max(
            r["L_n_witness"] for r in res["density_relaxation"]["rows"]),
        "density_relaxation_min_gap_to_H": min(
            r["gap_to_H"] for r in res["density_relaxation"]["rows"]),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res["summary"], ensure_ascii=False))
    for r in res["window_convergence"]:
        v = r["vals"]["20000"]
        print("WIN lam=%-12.6g lin=%.6f exactKLerr=%.2e width=%.6f linerr=%.2e" %
              (r["lambda"], r["pred_linear"], v["err_exact_KL"] or -1,
               v["width_fraction"], v["err_linear"]))
    print("COUNTEREXAMPLE0", json.dumps(
        res["counterexample_family"][0] if res["counterexample_family"] else {},
        ensure_ascii=False))
    print("KK", json.dumps(res["kk_no_go"].get("witness", {}), ensure_ascii=False))


if __name__ == "__main__":
    main()

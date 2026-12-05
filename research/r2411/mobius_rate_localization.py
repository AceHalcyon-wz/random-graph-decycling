# -*- coding: utf-8 -*-
"""R2411-A: rate-localization of the first negative Moebius-Abel partial sum.

Finite-graph theorem (unconditional, exact Fraction):
  Let w_j = pi_j - pi_{j+1}, pi_j = binom(n-j,K-j)/binom(n,K),
  mu_K = sum_{j=0}^{K} C_j w_j  (Abel form of R2410-A),
  j0 = min{j <= K : C_j < 0}.  Then
      max_{j >= j0} |C_j| * pi_{j0}  >=  (1-kappa) - mu_K,
  kappa = K/n.  Proof: the negative part N of sum_{j>=1} C_j w_j satisfies
  N >= (1-kappa) - mu_K and N <= max|C_j| * sum_{j>=j0} w_j = max|C_j|*pi_{j0}.

Rate corollary (conditional on (L): mu_K = e^{-H(kappa)n+o(n)}):
  max_{j>=j0}|C_j| >= e^{n*phi(j0/n) - O(log n)},
  phi(x) = int_0^x log((1-t)/(kappa-t)) dt,  phi(kappa) = H(kappa).

Structural facts (unconditional):
  C_j = 1 for j < s_min;  C_{s_min} = 1 - W_{s_min};
  j0 = s_min iff W_{s_min} >= 2;  |C_j| <= 2^{W_{<=j}}.

Engines: (A) 2^|W| subfamily enumeration (|W|<=20); (B) union-DP over 2^n
masks (always); anchor: independent direct pf count N_K/binom(n,K).
Discriminating controls: accept correct identities/inequality, reject six
deliberately wrong variants.  mpmath only for HEURISTIC rate display.
"""
import io
import json
import math
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2407"))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2409"))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2410"))
from kleitman_shadow_bound import pf_spectrum_dsu, er_edges, binom_int  # noqa: E402
from rate_bridge import minimal_witnesses  # noqa: E402
from janson_top_layer import pi_exact  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2411_mobius_rate_localization.json")
MAXW_ENUM = 20


def mobius_enum(W):
    """Engine A: enumerate all 2^|W| subfamilies, group by union size."""
    c = {}
    for mask in range(1 << len(W)):
        u = 0
        t = 0
        for i in range(len(W)):
            if (mask >> i) & 1:
                u |= W[i]
                t += 1
        j = bin(u).count("1")
        c[j] = c.get(j, 0) + (1 if t % 2 == 0 else -1)
    return c


def mobius_union_dp(n, W):
    """Engine B: incremental union-DP over vertex masks (independent of A)."""
    size = 1 << n
    dp = [0] * size
    dp[0] = 1
    for S in W:
        new = dp[:]
        for mask in range(size):
            v = dp[mask]
            if v:
                new[mask | S] -= v
        dp = new
    c = {}
    for mask in range(size):
        v = dp[mask]
        if v:
            j = bin(mask).count("1")
            c[j] = c.get(j, 0) + v
    return c


def phi_rate(kappa, x):
    """phi(x) = int_0^x log((1-t)/(kappa-t)) dt (closed form)."""
    # int log(1-t) dt = -(1-t)log(1-t) - t ; int log(kappa-t) dt = -(kappa-t)log(kappa-t) - t
    def A(t):
        return -(1 - t) * math.log(1 - t) - t
    def B(t):
        return -(kappa - t) * math.log(kappa - t) - t
    return (A(x) - A(0.0)) - (B(x) - B(0.0))


def symbolic_phi_check():
    import sympy as sp
    u = sp.Symbol("u", positive=True)
    v = sp.Symbol("v", positive=True)
    k = sp.Symbol("kappa", positive=True)
    # positive-domain substitutions avoid the log branch at t=kappa:
    # I1 = int_0^k log(1-t)dt = int_{1-k}^1 log(v)dv ; I2 = int_0^k log(k-t)dt = int_0^k log(u)du
    I1 = sp.integrate(sp.log(v), (v, 1 - k, 1))
    I2 = sp.integrate(sp.log(u), (u, 0, k))
    phi_k = sp.simplify(sp.expand_log(I1 - I2, force=True))
    H = -k * sp.log(k) - (1 - k) * sp.log(1 - k)
    resid = sp.simplify(sp.expand_log(phi_k - H, force=True))
    wrong = sp.simplify(phi_k - (H - k))
    return {"phi_kappa_closed_form": str(phi_k),
            "phi_kappa_minus_H_residual": str(resid),
            "accept_phi_kappa_eq_H": bool(resid == 0),
            "reject_phi_kappa_eq_H_minus_kappa": bool(wrong != 0)}


def zero_correspondence(N, c, n):
    """Numerically confirm the formal corollary of I_H(z)=(1+z)^n M_H(z/(1+z)):
    zeros(I_H) = {-1}^{n-d} union {omega/(1-omega) : M_H(omega)=0}, d=deg M_H.
    COMPUTATIONALLY_VERIFIED (numpy roots), supporting the exact identity."""
    import numpy as np
    K = max(k for k in range(n + 1) if N[k] > 0)
    Iz = [N[k] for k in range(K + 1)]
    d = max(j for j in range(n + 1) if c.get(j, 0))
    Mz = [c.get(j, 0) for j in range(d + 1)]
    zI = np.roots(Iz[::-1])
    zM = np.roots(Mz[::-1])
    pred = np.array([-1.0] * (n - d) + [w / (1 - w) for w in zM])
    # greedy nearest matching error
    used = [False] * len(pred)
    err = 0.0
    for z in zI:
        best, bi = 1e9, -1
        for i, p in enumerate(pred):
            if not used[i]:
                e = abs(z - p)
                if e < best:
                    best, bi = e, i
        used[bi] = True
        err = max(err, best)
    return {"n": n, "K": K, "deg_M": d, "n_minus_d": n - d,
            "num_zeros_I": len(zI), "num_zeros_M": len(zM),
            "max_matching_error": float(err),
            "pass": bool(err < 1e-6)}


def analyze(name, n, edges):
    N = pf_spectrum_dsu(n, edges)
    K = max(k for k in range(n + 1) if N[k] > 0)
    if K >= n or K < 3:
        return None
    W = minimal_witnesses(n, edges)
    if not W:
        return None
    muK = F(N[K], binom_int(n, K))
    kappa = F(K, n)
    sizes = [bin(S).count("1") for S in W]
    s_min = min(sizes)
    W_smin = sum(1 for s in sizes if s == s_min)
    W_le = {}
    run = 0
    for j in range(n + 1):
        run += sum(1 for s in sizes if s == j)
        W_le[j] = run
    cB = mobius_union_dp(n, W)
    cA = mobius_enum(W) if len(W) <= MAXW_ENUM else None
    nz = lambda d: {j: v for j, v in d.items() if v}
    engines_agree = (cA is None) or (nz(cA) == nz(cB))
    c = cB
    # partial sums C_j
    C = {}
    run = 0
    for j in range(n + 1):
        run += c.get(j, 0)
        C[j] = run
    # identities
    mob = sum(F(c.get(j, 0)) * pi_exact(n, K, j) for j in range(n + 1))
    w = {j: pi_exact(n, K, j) - pi_exact(n, K, j + 1) for j in range(n + 1)}
    abel = sum(F(C[j]) * w[j] for j in range(n + 1))
    id_mob = (mob == muK)
    id_abel = (abel == muK)
    # full generating-function duality I_H(z) = (1+z)^n M_H(z/(1+z)):
    # N_k = sum_j c_j binom(n-j, k-j) for every k (integer exact).
    id_allk = all(N[k] == sum(c.get(j, 0) * binom_int(n - j, k - j)
                              for j in range(n + 1)) for k in range(n + 1))
    # structural facts
    below_ok = all(C[j] == 1 for j in range(s_min))
    at_smin_ok = (C[s_min] == 1 - W_smin)
    # first negative over the FULL range (structural); support-restricted for lemma
    j0 = None
    for j in range(n + 1):
        if C[j] < 0:
            j0 = j
            break
    j0_char_ok = ((j0 == s_min) if W_smin >= 2 else (j0 is None or j0 > s_min))
    upper_ok = all(abs(C[j]) <= (1 << W_le[j]) for j in range(n + 1))
    # negative / positive parts over j>=1 (exact), tighter lemma N >= req
    Npart = sum(F(-C[j]) * w[j] for j in range(1, K + 1) if C[j] < 0)
    Ppart = sum(F(C[j]) * w[j] for j in range(1, K + 1) if C[j] > 0)
    req = (1 - kappa) - muK
    NP_identity = (Ppart - Npart == muK - (1 - kappa))
    j0_in_support = (j0 is not None and j0 <= K)
    lemma_ok = None
    tight_ok = None
    maxC = None
    if j0_in_support:
        maxC = max(abs(C[j]) for j in range(j0, K + 1))
        lemma_ok = (F(maxC) * pi_exact(n, K, j0) >= req)
        tight_ok = (Npart >= req)
    rec = {"name": name, "n": n, "m": len(edges), "K": K, "W": len(W),
           "s_min": s_min, "W_smin": W_smin,
           "engines_agree": bool(engines_agree),
           "engineA_used": cA is not None,
           "id_mobius_exact": bool(id_mob), "id_abel_exact": bool(id_abel),
           "id_duality_allk_exact": bool(id_allk),
           "C_below_smin_all_one": bool(below_ok),
           "C_smin_eq_1_minus_Wsmin": bool(at_smin_ok),
           "j0": j0, "j0_in_support": bool(j0_in_support),
           "j0_characterization_ok": bool(j0_char_ok),
           "upper_bound_2Wle_ok": bool(upper_ok),
           "NP_identity_exact": bool(NP_identity),
           "lemma_inequality_ok": (None if lemma_ok is None else bool(lemma_ok)),
           "tight_N_ge_req_ok": (None if tight_ok is None else bool(tight_ok)),
           "muK": str(muK), "maxC_ge_j0": maxC,
           "Npart": str(Npart), "Ppart": str(Ppart),
           "required_excursion": str(req),
           "c_support": {str(j): v for j, v in sorted(c.items()) if v},
           "C_profile": {str(j): C[j] for j in range(min(n, K + 3) + 1)}}
    # HEURISTIC rate display (not a gate); only when j0 in support so x<=kappa
    if j0_in_support and j0 > 0:
        x = j0 / n
        kk = K / n
        ph = phi_rate(kk, x)
        rec["rate_display_HEURISTIC"] = {
            "j0_over_n": x, "n_phi_j0": n * ph,
            "log2_required": (float(req) / math.log(2)) if req and req > 0 else None,
            "W_le_j0": W_le[j0]}
    return rec


def main():
    res = {"instances": [], "controls": {}, "symbolic": {}, "summary": {}}
    insts = []
    for n in (8, 9, 10, 11, 12, 13, 14):
        for c0 in (3, 4):
            for s in (1, 2, 3):
                insts.append((f"ER_n{n}_c{c0}_s{s}", n,
                              er_edges(n, c0, 9000 * n + 71 * s)))
    named = [
        ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        ("K5", 5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        ("bowtie", 5, [(0, 1), (1, 2), (0, 2), (2, 3), (2, 4), (3, 4)]),
        ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        ("C6", 6, [(i, (i + 1) % 6) for i in range(6)]),
        ("theta222", 7, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6),
                         (0, 3), (0, 6)]),
        ("two_bowties", 10, [(0, 1), (1, 2), (0, 2), (2, 3), (2, 4), (3, 4),
                             (5, 6), (6, 7), (5, 7), (7, 8), (7, 9), (8, 9)]),
        ("two_diamonds", 8, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3),
                             (4, 5), (4, 6), (4, 7), (5, 6), (5, 7)]),
    ]
    insts.extend(named)
    seen = set()
    for name, n, edges in insts:
        key = (n, tuple(sorted(tuple(sorted(e)) for e in edges)))
        if key in seen:
            continue
        seen.add(key)
        r = analyze(name, n, edges)
        if r is not None:
            res["instances"].append(r)
    recs = res["instances"]
    withj0 = [r for r in recs if r["j0_in_support"]]

    # ---- discriminating controls ----
    acc_id = all(r["id_mobius_exact"] and r["id_abel_exact"]
                 and r["id_duality_allk_exact"] for r in recs)
    acc_eng = all(r["engines_agree"] for r in recs)
    acc_struct = all(r["C_below_smin_all_one"] and r["C_smin_eq_1_minus_Wsmin"]
                     and r["j0_characterization_ok"] for r in recs)
    acc_upper = all(r["upper_bound_2Wle_ok"] for r in recs)
    acc_NP = all(r["NP_identity_exact"] for r in recs)
    acc_lemma = all(r["lemma_inequality_ok"] for r in withj0)
    acc_tight = all(r["tight_N_ge_req_ok"] for r in withj0)
    rej_sign = False
    rej_abel_cj = False
    rej_duality_wrong = False  # N_k = sum c_j binom(n-j,k) (missing -j) is wrong
    rej_P_ge_req = False       # positive part >= req is the wrong direction
    rej_telescope_shift = False  # sum_{j>=j0} w_j == pi_{j0+1} is wrong
    rej_j0_uncond = False
    rej_upper_strict = False
    acc_telescope = True
    for name, n, edges in insts:
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n + 1) if N[k] > 0)
        if K >= n or K < 3:
            continue
        W = minimal_witnesses(n, edges)
        if not W:
            continue
        muK = F(N[K], binom_int(n, K))
        c = mobius_union_dp(n, W)
        cpos = {j: abs(v) for j, v in c.items()}
        if sum(F(v) * pi_exact(n, K, j) for j, v in cpos.items()) != muK:
            rej_sign = True
        if sum(F(c.get(j, 0)) * (pi_exact(n, K, j) - pi_exact(n, K, j + 1))
               for j in range(n + 1)) != muK:
            rej_abel_cj = True
        if any(N[k] != sum(c.get(j, 0) * binom_int(n - j, k) for j in range(n + 1))
               for k in range(n + 1)):
            rej_duality_wrong = True
        C = {}
        run = 0
        for j in range(n + 1):
            run += c.get(j, 0)
            C[j] = run
        sizes = [bin(S).count("1") for S in W]
        s_min = min(sizes)
        W_smin = sum(1 for s in sizes if s == s_min)
        W_lt = {}
        run = 0
        for j in range(n + 1):
            W_lt[j] = run
            run += sum(1 for s in sizes if s == j)
        if any(abs(C[j]) > (1 << W_lt[j]) for j in range(n + 1)):
            rej_upper_strict = True
        if W_smin == 1:
            j0f = next((j for j in range(n + 1) if C[j] < 0), None)
            if j0f is None or j0f > s_min:
                rej_j0_uncond = True
        w = {j: pi_exact(n, K, j) - pi_exact(n, K, j + 1) for j in range(n + 1)}
        req = (1 - F(K, n)) - muK
        Ppart = sum(F(C[j]) * w[j] for j in range(1, K + 1) if C[j] > 0)
        if Ppart >= req and req > 0:
            pass
        else:
            if req > 0:
                rej_P_ge_req = True
        j0 = next((j for j in range(K + 1) if C[j] < 0), None)
        if j0 is not None:
            tel = sum(w[j] for j in range(j0, K + 1))
            if tel != pi_exact(n, K, j0):
                acc_telescope = False
            if tel == pi_exact(n, K, j0 + 1):
                pass
            else:
                rej_telescope_shift = True
    res["controls"] = {
        "accept_identities_exact": bool(acc_id),
        "accept_two_engines_agree": bool(acc_eng),
        "accept_structural_facts": bool(acc_struct),
        "accept_upper_bound": bool(acc_upper),
        "accept_NP_identity": bool(acc_NP),
        "accept_lemma_inequality": bool(acc_lemma),
        "accept_tight_N_ge_req": bool(acc_tight),
        "accept_telescope_sum_eq_pi_j0": bool(acc_telescope),
        "reject_wrong_sign_mobius": bool(rej_sign),
        "reject_abel_with_cj": bool(rej_abel_cj),
        "reject_duality_wrong_binom": bool(rej_duality_wrong),
        "reject_telescope_shifted": bool(rej_telescope_shift),
        "reject_j0_eq_smin_unconditional": bool(rej_j0_uncond),
        "reject_upper_bound_strict": bool(rej_upper_strict),
    }
    res["symbolic"] = symbolic_phi_check()
    res["zero_correspondence"] = []
    for name, n, edges in named:
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n + 1) if N[k] > 0)
        if K >= n or K < 3:
            continue
        W = minimal_witnesses(n, edges)
        if not W:
            continue
        c = mobius_union_dp(n, W)
        zc = zero_correspondence(N, c, n)
        zc["name"] = name
        res["zero_correspondence"].append(zc)
    res["summary"] = {
        "instances": len(recs),
        "with_j0_in_support": len(withj0),
        "identity_pass": sum(r["id_mobius_exact"] and r["id_abel_exact"] for r in recs),
        "engines_agree_pass": sum(r["engines_agree"] for r in recs),
        "lemma_pass": sum(bool(r["lemma_inequality_ok"]) for r in withj0),
        "tight_N_pass": sum(bool(r["tight_N_ge_req_ok"]) for r in withj0),
        "nontrivial_req_positive": sum(F(r["required_excursion"]) > 0 for r in withj0),
        "j0_eq_smin_instances": sum(r["j0"] == r["s_min"] for r in recs if r["j0"] is not None),
        "W_smin_eq_one_instances": sum(r["W_smin"] == 1 for r in recs),
        "max_W": max((r["W"] for r in recs), default=0),
        "zero_correspondence_pass": sum(z["pass"] for z in res["zero_correspondence"]),
        "zero_correspondence_total": len(res["zero_correspondence"]),
        "controls_discriminating": bool(
            acc_id and acc_eng and acc_struct and acc_upper and acc_NP
            and acc_lemma and acc_tight and acc_telescope
            and rej_sign and rej_abel_cj and rej_duality_wrong
            and rej_telescope_shift
            and rej_j0_uncond and rej_upper_strict
            and all(z["pass"] for z in res["zero_correspondence"])
            and res["symbolic"]["accept_phi_kappa_eq_H"]
            and res["symbolic"]["reject_phi_kappa_eq_H_minus_kappa"]),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res["summary"], ensure_ascii=False))
    print(json.dumps(res["controls"], ensure_ascii=False))
    print(json.dumps(res["symbolic"], ensure_ascii=False))
    for r in recs:
        if r["name"] in ("bowtie", "two_bowties", "two_diamonds", "K5"):
            print(r["name"], "n", r["n"], "K", r["K"], "W", r["W"],
                  "s_min", r["s_min"], "W_smin", r["W_smin"], "j0", r["j0"],
                  "lemma", r["lemma_inequality_ok"], "maxC", r["maxC_ge_j0"],
                  "req", r["required_excursion"])


if __name__ == "__main__":
    main()
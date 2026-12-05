# -*- coding: utf-8 -*-
"""R2300: exact law-of-total-covariance decomposition of Kahn's Rayleigh difference.

NEW METHODOLOGY (transported from Gupta arXiv:2609.26134 Prop 3.1 and
Ciceksiz-Ravichandran arXiv:2610.00549 Cor 3.3, Tang-Zhang arXiv:2603.10738
Remark 1.7): instead of trying to write the Rayleigh difference as a
coefficientwise SOS (which fails, R2281-A/D), decompose the covariance by
the FOREST EDGE-COUNT STRATUM m=|F|:

  Cov(X_e,X_f) = sum_k w_k ( p_ef^{(k)} - p_e^{(k)} p_f^{(k)} )     [within layer]
               + ( sum_k w_k p_e^{(k)} p_f^{(k)} - p_e p_f )          [between layers]

with w_k=A_k/A.  The first term is a fixed-component stratum covariance
(Tang-Zhang: negative for K_n large n); the second is
Cov(p_e^{(m)}, p_f^{(m)}) which is >=0 by Chebyshev since both p_e^{(m)} and
p_f^{(m)} increase in m.  Kahn p-NC is exactly the statement that the within
term dominates the between term.  The between term is the "variance term" that
Gupta isolates as -Var(m) in Delta(n), and Tang-Zhang Remark 1.7 says p-NC does
NOT pass between a measure and its truncations -- precisely because this
between-layer term is discarded by truncation.

This script verifies, with EXACT Fractions on small graphs:

 (G1) sum_e N_e = A E[m]
 (G2) sum_{e!=f, share a vertex} N_ef = A (E[D] - 2 E[m])
 (G3) sum_{e,f disjoint} N_ef = A (E[m^2] + E[m] - E[D])
 (G4) sum_{disjoint pairs} Q_ef = A^2 (E[D] - E[m] - Var(m))
        - sum_e N_e^2 - sum_{e!=f, share} N_e N_f
 (G5) for every pair: Cov = within + between exactly
 (G6) between >= 0 and within <= 0 on all tested graphs/pairs
 (G7) explicit certificates of Remark 1.7: a stratum with Cov^{(k)} > 0
      while the full measure has Cov < 0 (or vice versa)

Here Q_ef = N_e N_f - N_ef A = A^2 (-Cov), D = sum_v deg_F(v)^2.

Output: research/cert/r2300_total_cov.json
"""
import json
import os
from collections import defaultdict
from fractions import Fraction
from itertools import combinations

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named

HERE = os.path.dirname(os.path.abspath(__file__))


def accumulate(edges, nv):
    m = len(edges)
    masks = forest_masks(edges, nv)
    A = len(masks)
    Ak = defaultdict(int)
    Ne_k = defaultdict(lambda: defaultdict(int))   # k -> e -> count
    Nef_k = defaultdict(lambda: defaultdict(int))  # k -> (e,f) -> count
    Ne = defaultdict(int)
    Nef = defaultdict(int)
    s_m = s_m2 = s_D = 0
    degree = [0] * nv
    for mask in masks:
        k = bin(mask).count("1")
        Ak[k] += 1
        for v in range(nv):
            degree[v] = 0
        D = 0
        es = []
        for i, (u, v) in enumerate(edges):
            if (mask >> i) & 1:
                es.append(i)
                degree[u] += 1
                degree[v] += 1
        D = sum(d * d for d in degree)
        s_m += k
        s_m2 += k * k
        s_D += D
        for i in es:
            Ne[i] += 1
            Ne_k[k][i] += 1
        for i, j in combinations(es, 2):
            Nef[(i, j)] += 1
            Nef_k[k][(i, j)] += 1
    return {"A": A, "Ak": dict(Ak), "Ne": dict(Ne), "Nef": dict(Nef),
            "Ne_k": {k: dict(v) for k, v in Ne_k.items()},
            "Nef_k": {k: dict(v) for k, v in Nef_k.items()},
            "sm": s_m, "sm2": s_m2, "sD": s_D, "m": m, "nv": nv,
            "edges": edges}


def shares(e1, e2, edges):
    return bool(set(edges[e1]) & set(edges[e2]))


def analyse(name, edges, nv):
    d = accumulate(edges, nv)
    A, m = d["A"], d["m"]
    E_m = Fraction(d["sm"], A)
    E_D = Fraction(d["sD"], A)
    E_m2 = Fraction(d["sm2"], A)
    Var_m = E_m2 - E_m ** 2
    Edges = edges
    idx = list(range(m))
    # G1
    g1 = sum(d["Ne"].get(e, 0) for e in idx) - A * E_m
    # G2 / G3
    s_share = s_dis = 0
    qsum = 0
    for e, f in combinations(idx, 2):
        Nef = d["Nef"].get((e, f), 0)
        if shares(e, f, Edges):
            s_share += Nef
        else:
            s_dis += Nef
            qsum += d["Ne"].get(e, 0) * d["Ne"].get(f, 0) - Nef * A
    # Gupta's identities count ORDERED pairs (e,f), e != f; combinations()
    # above is unordered, hence the factor 2.
    g2 = 2 * s_share - A * (E_D - 2 * E_m)
    g3 = 2 * s_dis - A * (E_m2 + E_m - E_D)
    sumNe2 = sum(d["Ne"].get(e, 0) ** 2 for e in idx)
    sumNeNe_share = sum(d["Ne"].get(e, 0) * d["Ne"].get(f, 0)
                        for e, f in combinations(idx, 2) if shares(e, f, Edges))
    g4 = 2 * qsum - (A * A * (E_D - E_m - Var_m) - sumNe2 - 2 * sumNeNe_share)
    # G5/G6/G7 per pair
    pairs = []
    between_nonneg = within_nonpos = 0
    trunc_fail_full_ok = []
    trunc_fail_opposite = []
    for e, f in combinations(idx, 2):
        Ne, Nf = d["Ne"].get(e, 0), d["Ne"].get(f, 0)
        Nef = d["Nef"].get((e, f), 0)
        pe, pf, pef = Fraction(Ne, A), Fraction(Nf, A), Fraction(Nef, A)
        within = Fraction(0)
        between = Fraction(0)
        for k, Ak in d["Ak"].items():
            if Ak == 0:
                continue
            w = Fraction(Ak, A)
            pe_k = Fraction(d["Ne_k"].get(k, {}).get(e, 0), Ak)
            pf_k = Fraction(d["Ne_k"].get(k, {}).get(f, 0), Ak)
            pef_k = Fraction(d["Nef_k"].get(k, {}).get((e, f), 0), Ak)
            within += w * (pef_k - pe_k * pf_k)
            between += w * pe_k * pf_k
        between -= pe * pf
        cov = pef - pe * pf
        g5 = cov - (within + between)
        between_nonneg += int(between >= 0)
        within_nonpos += int(within <= 0)
        # stratum-level failures (Tang-Zhang Remark 1.7)
        bad_layers = []
        for k, Ak in d["Ak"].items():
            if Ak == 0:
                continue
            pe_k = Fraction(d["Ne_k"].get(k, {}).get(e, 0), Ak)
            pf_k = Fraction(d["Ne_k"].get(k, {}).get(f, 0), Ak)
            pef_k = Fraction(d["Nef_k"].get(k, {}).get((e, f), 0), Ak)
            ck = pef_k - pe_k * pf_k
            if ck > 0:
                bad_layers.append(k)
        if bad_layers and cov < 0:
            trunc_fail_full_ok.append([e, f, bad_layers[:3]])
        if bad_layers == [] and cov > 0:
            trunc_fail_opposite.append([e, f])
        pairs.append({"e": e, "f": f, "disjoint": not shares(e, f, Edges),
                      "Q": Ne * Nf - Nef * A, "cov": str(cov),
                      "within": str(within), "between": str(between),
                      "g5": str(g5),
                      "ratio_between_Var": str(between / Var_m) if Var_m else None,
                      "bad_layers": bad_layers[:3]})
    return {
        "name": name, "A": A, "m": m, "nv": nv,
        "E_m": str(E_m), "E_D": str(E_D), "Var_m": str(Var_m),
        "G1_residual": str(g1), "G2_residual": str(g2),
        "G3_residual": str(g3), "G4_residual": str(g4),
        "sum_disjoint_Q": qsum,
        "pairs": len(pairs),
        "between_nonneg": between_nonneg,
        "within_nonpos": within_nonpos,
        "trunc_fail_but_full_pNC": trunc_fail_full_ok[:8],
        "trunc_ok_but_full_fails": trunc_fail_opposite[:8],
        "sample": pairs[:6],
        "all_residuals_zero": all(x == 0 for x in (g1, g2, g3, g4)),
        "all_g5_zero": all(p["g5"] == "0" for p in pairs),
    }


def main():
    out = []
    graphs = dict(named())
    graphs["W4"] = ([(0, i) for i in range(1, 5)] +
                   [(1, 2), (2, 3), (3, 4), (4, 1)])
    for name in ("K4", "K5", "K33", "W4", "W5", "W6", "prism", "Q3",
                 "octa", "Petersen", "diamond2", "K34"):
        E = graphs[name]
        nv = max(max(e) for e in E) + 1
        r = analyse(name, E, nv)
        out.append(r)
        print(name, "A=", r["A"], "resid=", r["all_residuals_zero"],
              "g5=", r["all_g5_zero"], "between>=0", r["between_nonneg"],
              "/", r["pairs"], "within<=0", r["within_nonpos"],
              "truncfail_fullok", len(r["trunc_fail_but_full_pNC"]),
              flush=True)
    summary = {
        "graphs": len(out),
        "all_moment_identities_exact": all(r["all_residuals_zero"] for r in out),
        "all_total_covariance_exact": all(r["all_g5_zero"] for r in out),
        "between_layer_term_nonneg": sum(r["between_nonneg"] for r in out),
        "within_layer_term_nonpos": sum(r["within_nonpos"] for r in out),
        "total_pairs": sum(r["pairs"] for r in out),
        "graphs_with_truncation_counterexample":
            [r["name"] for r in out if r["trunc_fail_but_full_pNC"]],
        "counterexamples": [
            {"name": r["name"], "cases": r["trunc_fail_but_full_pNC"][:2]}
            for r in out if r["trunc_fail_but_full_pNC"]][:6],
    }
    p = os.path.join(HERE, "r2300_total_cov.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False)[:4000], flush=True)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R2407-A (part B): vertex/edge bigraded shadow-measure interface.

Two exact, model-bridging identities and one structural no-go.

  Vertex side: mu_k = N_k/binom(n,k), N_k = #{A subset V, |A|=k, G[A] pf};
               nu_n(j) = mu_j - mu_{j+1} >= 0, sum_j nu_n(j) = 1;
               Pr_{A~Bern(p)}[G[A] pf] = sum_j nu_n(j) B_{n,p}(j).
  Edge side:   tilde_mu_j = I_j/binom(m,j), I_j = #{F subset E, |F|=j, F forest};
               tilde_eta_j = tilde_mu_j - tilde_mu_{j+1} >= 0, sum_j = 1;
               LS_G(w) := Z^edge_G(w)/(1+w)^m = Pr_{F~Bern(q)}[F forest]
                        = sum_j tilde_eta_j B_{m,q}(j),  q = w/(1+w).

Both are the SAME "shadow measure times binomial tail" functional, instantiated
on the vertex grading and on the edge grading.  The two measures are NOT
recoverable from one another, nor from the Laplacian spectrum: the R2369-A(v)
cospectral pair below has identical det(rI+L) but different (nu_n, tilde_eta).
This is the shadow-measure version of the bigraded collapse theorem R2366-A.

Gates: exact Fraction, full 2^n and 2^m subset enumeration, sympy exact
characteristic polynomial, two independent engines, discriminating control set.
"""
import io
import json
import math
import os
from fractions import Fraction as F

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2407_bigraded_shadow_interface.json")

G1 = [(0, 2), (1, 2), (1, 3), (1, 4), (2, 5), (3, 5), (4, 5)]
G2 = [(0, 2), (0, 5), (1, 3), (1, 4), (2, 3), (3, 4), (3, 5)]


def laplacian(n, edges):
    L = [[0] * n for _ in range(n)]
    for (u, v) in edges:
        L[u][u] += 1
        L[v][v] += 1
        L[u][v] -= 1
        L[v][u] -= 1
    return sp.Matrix(L)


def vertex_spectrum(n, edges):
    """Full 2^n; per-component e_C <= |C| (pseudoforest)."""
    N = [0] * (n + 1)
    for mask in range(1 << n):
        parent = list(range(n))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for (u, v) in edges:
            if ((mask >> u) & 1) and ((mask >> v) & 1):
                ru, rv = find(u), find(v)
                if ru != rv:
                    parent[rv] = ru
        vc, ec = {}, {}
        for v in range(n):
            if (mask >> v) & 1:
                r = find(v)
                vc[r] = vc.get(r, 0) + 1
        for (u, v) in edges:
            if ((mask >> u) & 1) and ((mask >> v) & 1):
                r = find(u)
                ec[r] = ec.get(r, 0) + 1
        if all(ec.get(r, 0) <= vc.get(r, 0) for r in vc):
            N[bin(mask).count("1")] += 1
    return N


def edge_spectrum(n, m, edges):
    """Full 2^m; acyclic edge subsets (forest)."""
    I = [0] * (m + 1)
    for mask in range(1 << m):
        parent = list(range(n))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        ok = True
        for i, (u, v) in enumerate(edges):
            if (mask >> i) & 1:
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                parent[rv] = ru
        if ok:
            I[bin(mask).count("1")] += 1
    return I


def shadow(counts, total):
    """Normalized-density backward difference; probability vector."""
    K = max([k for k in range(total + 1) if counts[k] > 0], default=0)
    mu = [F(counts[k], math.comb(total, k)) for k in range(K + 1)] + [F(0)]
    d = [mu[j] - mu[j + 1] for j in range(K + 1)]
    return d, K, mu


def B_tail(N, j, q):
    return sum(F(math.comb(N, k)) * q ** k * (1 - q) ** (N - k)
               for k in range(j + 1))


def direct_vertex(N, lam):
    n = len(N) - 1
    return sum(F(N[k]) * lam ** k for k in range(len(N))) / (1 + lam) ** n


def direct_edge(I, w):
    m = len(I) - 1
    return sum(F(I[j]) * w ** j for j in range(len(I))) / (1 + w) ** m


def analyse(n, edges, lam, w):
    m = len(edges)
    N = vertex_spectrum(n, edges)
    I = edge_spectrum(n, m, edges)
    nu, K, mu = shadow(N, n)
    eta, Ke, mue = shadow(I, m)
    p = lam / (1 + lam)
    q = w / (1 + w)

    v_direct = direct_vertex(N, lam)
    v_shadow = sum(nu[j] * B_tail(n, j, p) for j in range(K + 1))
    e_direct = direct_edge(I, w)
    e_shadow = sum(eta[j] * B_tail(m, j, q) for j in range(Ke + 1))

    L = laplacian(n, edges)
    r = sp.symbols("r")
    cp = sp.Poly((r * sp.eye(n) - L).det(), r)

    return {
        "n": n, "m": m, "K": K, "K_edge": Ke,
        "N": N, "I": I,
        "nu": [str(x) for x in nu],
        "eta": [str(x) for x in eta],
        "nu_nonneg": all(x >= 0 for x in nu),
        "eta_nonneg": all(x >= 0 for x in eta),
        "nu_sums_to_one": sum(nu) == 1,
        "eta_sums_to_one": sum(eta) == 1,
        "vertex_identity": v_direct == v_shadow,
        "edge_identity": e_direct == e_shadow,
        "vertex_prob": str(v_direct),
        "edge_LS": str(e_direct),
        "charpoly_det_rI_plus_L": str(cp.as_expr().expand()),
        "lambda": str(lam), "w": str(w),
    }


def main():
    a1 = analyse(6, G1, F(2), F(1))
    a2 = analyse(6, G2, F(2), F(1))
    out = {"G1": a1, "G2": a2, "controls": {}}
    out["controls"]["cospectral_det_rI_plus_L"] = (
        a1["charpoly_det_rI_plus_L"] == a2["charpoly_det_rI_plus_L"])
    out["controls"]["same_N_vertex_spectrum"] = a1["N"] == a2["N"]
    out["controls"]["same_I_edge_spectrum"] = a1["I"] == a2["I"]
    out["controls"]["same_nu"] = a1["nu"] == a2["nu"]
    out["controls"]["same_eta"] = a1["eta"] == a2["eta"]
    out["controls"]["both_vertex_identities"] = (
        a1["vertex_identity"] and a2["vertex_identity"])
    out["controls"]["both_edge_identities"] = (
        a1["edge_identity"] and a2["edge_identity"])
    out["controls"]["both_nu_probability_vectors"] = (
        a1["nu_nonneg"] and a2["nu_nonneg"] and
        a1["nu_sums_to_one"] and a2["nu_sums_to_one"])
    out["controls"]["both_eta_probability_vectors"] = (
        a1["eta_nonneg"] and a2["eta_nonneg"] and
        a1["eta_sums_to_one"] and a2["eta_sums_to_one"])

    # Discriminating controls: 1 correct accepted, 4+ deliberately wrong rejected
    out["controls"]["accept_correct_cospectral_separation"] = bool(
        out["controls"]["cospectral_det_rI_plus_L"] and
        (not out["controls"]["same_nu"] or not out["controls"]["same_eta"]))
    out["controls"]["reject_spectral_determines_nu"] = bool(
        out["controls"]["cospectral_det_rI_plus_L"] and
        out["controls"]["same_nu"])
    out["controls"]["reject_vertex_grading_equals_edge_grading"] = bool(
        a1["N"] == a1["I"][:len(a1["N"])])
    out["controls"]["reject_raw_count_differences_nonneg"] = bool(
        all(F(a1["N"][j] - a1["N"][j + 1]) >= 0
            for j in range(len(a1["N"]) - 1)))
    out["controls"]["reject_shadow_identity_violated"] = bool(
        not a1["vertex_identity"] or not a1["edge_identity"])

    # Second rational point, independent check of the two identities
    a3 = analyse(6, G1, F(5), F(3))
    a4 = analyse(6, G2, F(5), F(3))
    out["second_point"] = {
        "lambda": "5", "w": "3",
        "vertex_identity_G1": a3["vertex_identity"],
        "edge_identity_G1": a3["edge_identity"],
        "vertex_identity_G2": a4["vertex_identity"],
        "edge_identity_G2": a4["edge_identity"],
        "nu_probability_G1": a3["nu_sums_to_one"] and a3["nu_nonneg"],
        "eta_probability_G1": a3["eta_sums_to_one"] and a3["eta_nonneg"],
    }

    # Wilcox-style extra instances: small named graphs with different (n,m)
    extra = []
    for name, n, edges in (
            ("C4", 4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
            ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
            ("bowtie", 5, [(0, 1), (1, 2), (0, 2), (2, 3), (2, 4), (3, 4)]),
            ("C5", 5, [(i, (i + 1) % 5) for i in range(5)])):
        a = analyse(n, edges, F(2), F(1))
        extra.append({"name": name, "n": n, "m": len(edges),
                      "vertex_identity": a["vertex_identity"],
                      "edge_identity": a["edge_identity"],
                      "nu_prob": a["nu_sums_to_one"] and a["nu_nonneg"],
                      "eta_prob": a["eta_sums_to_one"] and a["eta_nonneg"]})
    out["extra_instances"] = extra
    out["summary"] = {
        "all_vertex_identities": all(x["vertex_identity"] for x in
                                     [a1, a2, a3, a4] + extra),
        "all_edge_identities": all(x["edge_identity"] for x in
                                   [a1, a2, a3, a4] + extra),
        "all_shadow_measures_probability": all(
            x.get("nu_sums_to_one", False) and x.get("eta_sums_to_one", False)
            for x in [a1, a2, a3, a4]),
        "cospectral_pair_separated": bool(
            out["controls"]["accept_correct_cospectral_separation"]),
        "controls_discriminating": bool(
            out["controls"]["accept_correct_cospectral_separation"] and
            not out["controls"]["reject_spectral_determines_nu"] and
            not out["controls"]["reject_vertex_grading_equals_edge_grading"] and
            not out["controls"]["reject_raw_count_differences_nonneg"] and
            not out["controls"]["reject_shadow_identity_violated"]),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(json.dumps(out["summary"], ensure_ascii=False))
    print(json.dumps(out["controls"], ensure_ascii=False))
    print("G1 nu =", a1["nu"])
    print("G2 nu =", a2["nu"])
    print("G1 eta =", a1["eta"])
    print("G2 eta =", a2["eta"])
    print("charpoly =", a1["charpoly_det_rI_plus_L"])


if __name__ == "__main__":
    main()

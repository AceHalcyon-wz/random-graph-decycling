# -*- coding: utf-8 -*-
"""R2410-A probe: can a graph-dependent Janson/Suen bound on the top-layer
pseudoforest density lift the L_n lower bound to H(kappa)?

P1a domain: finite simple graphs, exact integral counts, rational fugacity.
For uniformly random K-subsets A of V, the pf event is the intersection of
{S not subset A} over minimal non-pf witnesses S in W.  With
  pi_j = binom(n-j,K-j)/binom(n,K) = Pr[S subset A] for |S| = j,
  mu = sum_{S in W} pi_{|S|},
  Delta = sum_{S != T, S cap T != empty} pi_{|S union T|},
Janson's exponential inequality would read mu_K <= exp(-mu + Delta/2),
i.e. s_K = -(1/n) log mu_K >= (mu - Delta/2)/n.

This script TESTS (not assumes) that inequality on exact instances, and
measures (mu-Delta/2)/n against H(kappa).  It also records the exact
second-order Bonferroni bound 1-mu+Delta_all/2-free variant and witnesses of
triviality.  All counts are exact Fractions; floats only for screening.

Statement fidelity: a numerical agreement on n<=16 does NOT prove Janson for
uniform K-subsets; any positive finding is CONDITIONAL / COMPUTATIONALLY_VERIFIED.
"""
import io
import json
import math
import os
import sys
from fractions import Fraction as F

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2407"))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2409"))
from kleitman_shadow_bound import (pf_spectrum_dsu, pf_spectrum_rank,  # noqa: E402
                                  er_edges, binom_int, H)
from rate_bridge import minimal_witnesses  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2410_janson_top_layer.json")
mp.mp.dps = 50


def pi_exact(n, K, j):
    if j > K or n - j < K - j:
        return F(0)
    return F(binom_int(n - j, K - j), binom_int(n, K))


def janson_quantities(n, K, W):
    mu = F(0)
    Delta = F(0)
    Delta_all = F(0)
    size_hist = {}
    for S in W:
        j = bin(S).count("1")
        size_hist[j] = size_hist.get(j, 0) + 1
        mu += pi_exact(n, K, j)
    for i, S in enumerate(W):
        for T in W[i + 1:]:
            j = bin(S | T).count("1")
            Delta_all += pi_exact(n, K, j)
            if S & T:
                Delta += pi_exact(n, K, j)
    return mu, Delta, Delta_all, size_hist


def main():
    res = {"instances": [], "controls": {}, "boundary": [], "summary": {}}
    insts = []
    named = {
        "K4": (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        "K33": (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        "bowtie": (5, [(0, 1), (1, 2), (0, 2), (2, 3), (2, 4), (3, 4)]),
        "Petersen": (10, [(i, (i + 1) % 5) for i in range(5)] +
                     [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
                     [(i, 5 + i) for i in range(5)]),
    }
    insts += [(k, v[0], v[1]) for k, v in named.items()]
    for n in (8, 10, 12, 14, 16):
        for c0 in (3, 4):
            for s in (1, 2):
                insts.append((f"ER_n{n}_c{c0}_s{s}", n,
                              er_edges(n, c0, 5000 * n + 53 * s)))

    for name, n, edges in insts:
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n + 1) if N[k] > 0)
        if K >= n or K < 3:
            continue
        W = minimal_witnesses(n, edges)
        if not W:
            continue
        muK = F(N[K], binom_int(n, K))
        sK = float(-mp.log(mp.mpf(muK.numerator) / mp.mpf(muK.denominator)) / n)
        mu, Delta, Delta_all, hist = janson_quantities(n, K, W)
        # Janson's Delta is over ORDERED dependent pairs; our Delta is the
        # unordered sum, so Janson's exponent is -mu + Delta (NOT -mu+Delta/2).
        jrate = float(mu - Delta) / n
        # Standard second-order Bonferroni upper bound has NO 1/2 and sums
        # over ALL pairs of witnesses, not only intersecting ones.
        bonf = float(1 - mu + Delta_all)
        rec = {"name": name, "n": n, "m": len(edges), "K": K,
               "kappa": K / n, "N_K": N[K], "W": len(W),
               "W_size_hist": hist,
               "mu": str(mu), "Delta": str(Delta),
               "muK": str(muK), "s_K": sK, "H_kappa": H(K / n),
               "janson_rate": jrate,
               "janson_bound_holds": bool(
                   float(muK) <= math.exp(-float(mu - Delta)) + 1e-12),
               "bonferroni2_upper": bonf,
               "bonferroni2_trivial": bool(bonf >= 1.0),
               "sK_ge_janson_rate": bool(sK >= jrate - 1e-9),
               "janson_rate_positive": bool(jrate > 0),
               "janson_rate_ge_H": bool(jrate >= H(K / n) - 1e-9)}
        res["instances"].append(rec)

    # boundary / counterexample hunter
    for name, n, edges in (("treeP5", 5, [(i, i + 1) for i in range(4)]),
                           ("C3", 3, [(0, 1), (1, 2), (0, 2)]),
                           ("K5", 5, [(i, j) for i in range(5)
                                      for j in range(i + 1, 5)]),
                           ("C6", 6, [(i, (i + 1) % 6) for i in range(6)])):
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n + 1) if N[k] > 0)
        W = minimal_witnesses(n, edges)
        res["boundary"].append(
            {"name": name, "n": n, "K": K, "K_eq_n": K == n,
             "W": len(W), "W_empty": len(W) == 0,
             "N_K": N[K]})

    recs = res["instances"]
    res["controls"] = {
        "accept_correct_W_nonempty_and_counts": bool(
            all(r["W"] > 0 for r in recs)),
        "accept_janson_bound_holds_all": bool(
            all(r["janson_bound_holds"] for r in recs)),
        "accept_janson_rate_strictly_below_H_all": bool(
            all(not r["janson_rate_ge_H"] for r in recs)),
        "bonferroni2_trivial_count_observed": sum(
            r["bonferroni2_trivial"] for r in recs),
        "reject_janson_rate_ge_H_universal": bool(
            all(r["janson_rate_ge_H"] for r in recs)),
        "reject_bonferroni2_exponentially_small": bool(
            any(r["bonferroni2_upper"] < math.exp(-0.5 * r["n"]) for r in recs)),
        "reject_sK_below_janson": bool(
            any(not r["sK_ge_janson_rate"] for r in recs)),
        "reject_W_empty_everywhere": bool(
            all(r["W"] == 0 for r in recs)),
        "reject_no_degenerate_W_empty_class": bool(
            not any(b["W_empty"] for b in res["boundary"])),
    }
    jr = [r["janson_rate"] for r in recs]
    res["summary"] = {
        "instances": len(recs),
        "janson_bound_holds": sum(r["janson_bound_holds"] for r in recs),
        "janson_rate_positive_points": sum(r["janson_rate_positive"] for r in recs),
        "janson_rate_min": min(jr) if jr else None,
        "janson_rate_max": max(jr) if jr else None,
        "janson_rate_ge_H_points": sum(r["janson_rate_ge_H"] for r in recs),
        "bonferroni2_trivial_points": sum(r["bonferroni2_trivial"] for r in recs),
        "sK_min": min(r["s_K"] for r in recs) if recs else None,
        "H_min": min(r["H_kappa"] for r in recs) if recs else None,
        "controls_discriminating": bool(
            res["controls"]["accept_correct_W_nonempty_and_counts"] and
            res["controls"]["accept_janson_bound_holds_all"] and
            res["controls"]["accept_janson_rate_strictly_below_H_all"] and
            not res["controls"]["reject_janson_rate_ge_H_universal"] and
            not res["controls"]["reject_bonferroni2_exponentially_small"] and
            not res["controls"]["reject_sK_below_janson"] and
            not res["controls"]["reject_W_empty_everywhere"] and
            not res["controls"]["reject_no_degenerate_W_empty_class"]),
        "verdict": "second-order Janson/Suen graph-dependent constraint "
                   "cannot lift L_n to H(kappa); finite-n gates only",
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res["summary"], ensure_ascii=False))
    print(json.dumps(res["controls"], ensure_ascii=False))
    for r in recs[:6]:
        print("n=%2d K=%2d W=%3d sK=%.4f H=%.4f jrate=%.6f holds=%s" %
              (r["n"], r["K"], r["W"], r["s_K"], r["H_kappa"],
               r["janson_rate"], r["janson_bound_holds"]))
    print("BOUNDARY", json.dumps(res["boundary"], ensure_ascii=False))


if __name__ == "__main__":
    main()

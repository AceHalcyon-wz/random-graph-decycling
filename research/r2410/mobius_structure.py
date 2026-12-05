# -*- coding: utf-8 -*-
"""R2410-A (part B): structure of the exact inclusion-exclusion coefficients
for the top-layer pseudoforest density.

For uniform K-subsets A, with W the family of minimal non-pf vertex sets,
  mu_K = Pr[A pf] = sum_{T subset W} (-1)^{|T|} pi_{|union T|},
  pi_j = binom(n-j,K-j)/binom(n,K).
Grouping by j = |union T| gives an (n+1)-term signed expansion
  mu_K = sum_j c_j pi_j,  c_j = sum_{T: |union T|=j} (-1)^{|T|}.
This is the "exponential-many terms compressed into finitely many signed
terms" object.  We test whether (c_j) has a sign pattern / closed form that
can be turned into an explicit nonnegative certificate.

Gates: exact Fraction, full 2^W enumeration on small-W instances, independent
engine check mu_K = N_K/binom(n,K), discriminating controls.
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
from kleitman_shadow_bound import pf_spectrum_dsu, er_edges, binom_int  # noqa: E402
from rate_bridge import minimal_witnesses  # noqa: E402
from janson_top_layer import pi_exact  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2410_mobius_structure.json")
MAXW = 15


def mobius_coeffs(n, W):
    c = {}
    nterms = 0
    for mask in range(1 << len(W)):
        u = 0
        t = 0
        for i in range(len(W)):
            if (mask >> i) & 1:
                u |= W[i]
                t += 1
        j = bin(u).count("1")
        c[j] = c.get(j, 0) + (1 if t % 2 == 0 else -1)
        nterms += 1
    return c, nterms


def main():
    res = {"instances": [], "controls": {}, "summary": {}}
    insts = []
    for n in (6, 7, 8, 9, 10):
        for c0 in (2, 3, 4):
            for s in (1, 2, 3, 4):
                insts.append((f"ER_n{n}_c{c0}_s{s}", n,
                              er_edges(n, c0, 7000 * n + 67 * s)))
    for name, n, edges in (("K4", 4, [(i, j) for i in range(4)
                                      for j in range(i + 1, 4)]),
                           ("bowtie", 5, [(0, 1), (1, 2), (0, 2),
                                          (2, 3), (2, 4), (3, 4)]),
                           ("K5", 5, [(i, j) for i in range(5)
                                      for j in range(i + 1, 5)])):
        insts.append((name, n, edges))

    seen = set()
    for name, n, edges in insts:
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n + 1) if N[k] > 0)
        if K >= n or K < 3:
            continue
        W = minimal_witnesses(n, edges)
        if not W or len(W) > MAXW:
            continue
        key = (n, tuple(sorted(tuple(sorted(e)) for e in edges)))
        if key in seen:
            continue
        seen.add(key)
        muK = F(N[K], binom_int(n, K))
        c, nterms = mobius_coeffs(n, W)
        check = sum(F(cj) * pi_exact(n, K, j) for j, cj in c.items())
        nz = {j: cj for j, cj in c.items() if cj != 0}
        alt = all(((-1) ** j) * cj >= 0 for j, cj in nz.items())
        alt_shift = all(((-1) ** (j + 1)) * cj >= 0 for j, cj in nz.items())
        # Abel summation: mu_K = sum_j C_j (pi_j - pi_{j+1}) with
        # C_j = sum_{i<=j} c_i, since C_n = (1-1)^{|W|} = 0.
        # If all C_j >= 0 this is an EXPLICIT NONNEGATIVE (signed-free) sum.
        partial = {}
        run = 0
        for j in range(n):
            run += c.get(j, 0)
            partial[j] = run
        abel = sum(F(partial[j]) *
                   (pi_exact(n, K, j) - pi_exact(n, K, j + 1))
                   for j in range(n))
        all_C_nonneg = all(v >= 0 for v in partial.values())
        all_C_nonpos = all(v <= 0 for v in partial.values())
        rec = {"name": name, "n": n, "m": len(edges), "K": K,
               "W": len(W), "nterms_2powerW": nterms,
               "c": {str(j): cj for j, cj in sorted(nz.items())},
               "support_size": len(nz),
               "sum_abs_c": sum(abs(cj) for cj in nz.values()),
               "identity_exact": bool(check == muK),
               "muK": str(muK), "check": str(check),
               "alternating_sign_cj": bool(alt),
               "alternating_sign_shifted": bool(alt_shift),
               "all_cj_nonnegative": bool(all(cj >= 0 for cj in nz.values())),
               "c0": c.get(0, 0),
               "partial_sums_C": {str(j): v for j, v in partial.items()},
               "all_C_nonnegative": bool(all_C_nonneg),
               "all_C_nonpositive": bool(all_C_nonpos),
               "abel_identity_exact": bool(abel == muK),
               "max_C": max(partial.values())}
        res["instances"].append(rec)

    recs = res["instances"]
    res["controls"] = {
        "accept_all_identities_exact": bool(
            all(r["identity_exact"] for r in recs)),
        "accept_c0_is_one": bool(all(r["c0"] == 1 for r in recs)),
        "accept_compression_is_finite": bool(
            all(r["support_size"] <= r["n"] + 1 for r in recs)),
        "accept_abel_identity_exact": bool(
            all(r["abel_identity_exact"] for r in recs)),
        "partial_sums_all_nonnegative_instances": sum(
            r["all_C_nonnegative"] for r in recs),
        "reject_all_cj_nonnegative_universal": bool(
            all(r["all_cj_nonnegative"] for r in recs)),
        "reject_alternating_sign_universal": bool(
            all(r["alternating_sign_cj"] for r in recs)),
        "reject_no_negative_coefficient": bool(
            all(all(v >= 0 for v in map(int, r["c"].values())) for r in recs)),
        "reject_identity_fails": bool(
            any(not r["identity_exact"] for r in recs)),
    }
    res["summary"] = {
        "instances": len(recs),
        "identity_pass": sum(r["identity_exact"] for r in recs),
        "c0_pass": sum(r["c0"] == 1 for r in recs),
        "negative_coefficient_instances": sum(
            any(int(v) < 0 for v in r["c"].values()) for r in recs),
        "alternating_sign_instances": sum(
            r["alternating_sign_cj"] for r in recs),
        "shifted_alternating_instances": sum(
            r["alternating_sign_shifted"] for r in recs),
        "max_support": max((r["support_size"] for r in recs), default=0),
        "max_sum_abs_c": max((r["sum_abs_c"] for r in recs), default=0),
        "abel_identity_pass": sum(r["abel_identity_exact"] for r in recs),
        "all_C_nonnegative_instances": sum(
            r["all_C_nonnegative"] for r in recs),
        "controls_discriminating": bool(
            res["controls"]["accept_all_identities_exact"] and
            res["controls"]["accept_c0_is_one"] and
            res["controls"]["accept_compression_is_finite"] and
            res["controls"]["accept_abel_identity_exact"] and
            not res["controls"]["reject_all_cj_nonnegative_universal"] and
            not res["controls"]["reject_alternating_sign_universal"] and
            not res["controls"]["reject_no_negative_coefficient"] and
            not res["controls"]["reject_identity_fails"]),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res["summary"], ensure_ascii=False))
    print(json.dumps(res["controls"], ensure_ascii=False))
    for r in recs[:4]:
        print(r["name"], "n", r["n"], "K", r["K"], "W", r["W"],
              "c", r["c"], "muK", r["muK"])
    print("negative examples:")
    for r in recs:
        if any(int(v) < 0 for v in r["c"].values()):
            print(" ", r["name"], r["c"])
            break


if __name__ == "__main__":
    main()

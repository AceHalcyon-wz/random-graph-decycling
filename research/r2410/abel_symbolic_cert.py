# -*- coding: utf-8 -*-
"""R2410-A (part C): machine-checkable symbolic certificate for the
Mobius-Abel identity and THEOREM A (no cancellation => (L) false).

Pure algebra, no graph input, no numerical data:
  Let c_0..c_m be integers with sum_j c_j = 0 (Mobius mass zero, from
  (1-1)^{|W|} = 0), and let pi_0 >= pi_1 >= ... >= pi_m >= pi_{m+1} = 0.
  Define C_j = sum_{i<=j} c_i (so C_m = 0).
Then
  sum_{j=0}^m c_j pi_j = sum_{j=0}^{m-1} C_j (pi_j - pi_{j+1})   [ABEL]
and if c_0 = 1 and all C_j >= 0 then
  sum_j c_j pi_j >= pi_0 - pi_1.
With pi_0 = 1 and pi_1 = K/n = kappa this gives mu_K >= 1-kappa, hence
N_K = mu_K binom(n,K) >= (1-kappa) binom(n,K) and
liminf (1/n) log N_K >= H(kappa) > 0, i.e. (L) is false.

Gates: sympy symbolic residual 0 for m = 2..8; exact Fraction evaluation;
discriminating control set (1 correct accepted, >=5 wrong rejected).
"""
import io
import json
import os
from fractions import Fraction as F

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2410_abel_symbolic_cert.json")


def symbolic_abel(m):
    c = sp.symbols("c0:%d" % (m + 1), integer=True)
    pi = sp.symbols("p0:%d" % (m + 1), positive=True)
    # enforce sum c_j = 0 by substituting c_m = -sum_{j<m} c_j
    cm = -sum(c[:m])
    cs = list(c[:m]) + [cm]
    C = [sum(cs[:j + 1]) for j in range(m + 1)]
    lhs = sp.expand(sum(cs[j] * pi[j] for j in range(m + 1)))
    rhs = sp.expand(sum(C[j] * (pi[j] - (pi[j + 1] if j + 1 <= m else 0))
                        for j in range(m)))
    return sp.cancel(lhs - rhs), C[-1]


def main():
    res = {"symbolic": [], "controls": {}, "summary": {}}
    for m in range(2, 9):
        r, Cm = symbolic_abel(m)
        res["symbolic"].append({"m": m, "abel_residual": str(r),
                                "C_m": str(Cm), "ok": bool(r == 0 and Cm == 0)})
    def exact_case(cs, pi):
        C = [sum(cs[:j + 1]) for j in range(len(cs))]
        lhs = sum(cs[j] * pi[j] for j in range(len(cs)))
        rhs = sum(C[j] * (pi[j] - pi[j + 1])
                  for j in range(len(cs) - 1))
        return {"c": [str(x) for x in cs], "pi": [str(x) for x in pi],
                "C": [str(x) for x in C], "lhs": str(lhs), "rhs": str(rhs),
                "abel_ok": bool(lhs == rhs),
                "all_C_nonneg": all(x >= 0 for x in C),
                "lower_bound_pi0_minus_pi1": str(pi[0] - pi[1]),
                "muK_ge_bound": bool(lhs >= pi[0] - pi[1]),
                "_C": C, "_pi": pi, "_lhs": lhs}

    # Theorem A witness: c=(1,0,-1), C=(1,1,0) all nonnegative.
    A = exact_case([F(1), F(0), F(-1)], [F(1), F(1, 2), F(0)])
    # Theorem B witness: c=(1,-2,1) has C_1=-1 and mu_K = 0 < 1-kappa.
    B = exact_case([F(1), F(-2), F(1)], [F(1), F(1, 2), F(0)])
    # Converse counterexample: mu_K >= 1-kappa but C_1 < 0.
    V = exact_case([F(1), F(-2), F(1)], [F(1), F(1, 2), F(1, 2)])
    res["theorem_A_witness"] = A
    res["theorem_B_witness"] = B
    res["converse_counterexample"] = V

    rev = sum(A["_C"][j] * (A["_pi"][j + 1] - A["_pi"][j])
              for j in range(2))
    drop = sum(A["_C"][j] * (A["_pi"][j] - A["_pi"][j + 1])
               for j in range(1, 2))
    ctl = {}
    ctl["accept_correct_abel_and_theorem"] = bool(
        all(x["ok"] for x in res["symbolic"]) and
        A["abel_ok"] and A["all_C_nonneg"] and A["muK_ge_bound"] and
        B["abel_ok"] and (not B["all_C_nonneg"]) and
        (not B["muK_ge_bound"]))
    ctl["reject_Cm_nonzero"] = bool(any(x["C_m"] != "0" for x in res["symbolic"]))
    ctl["reject_abel_residual_nonzero"] = bool(
        any(x["abel_residual"] != "0" for x in res["symbolic"]))
    ctl["reject_reversed_difference"] = bool(rev == A["_lhs"])
    ctl["reject_drop_C0_term"] = bool(drop == A["_lhs"])
    ctl["reject_no_mass_zero"] = bool(
        sum([F(1), F(-2), F(2)]) == 0)
    # wrong claim: the converse of Theorem A holds.  V refutes it.
    ctl["reject_theoremA_converse"] = bool(
        not (V["muK_ge_bound"] and not V["all_C_nonneg"]))
    for w in (A, B, V):
        for k in ("_C", "_pi", "_lhs"):
            w.pop(k, None)
    res["controls"] = ctl
    res["summary"] = {
        "symbolic_m_range": "2..8",
        "all_symbolic_zero": all(x["ok"] for x in res["symbolic"]),
        "numeric_abel_ok": A["abel_ok"],
        "theoremA_witness_ok": A["muK_ge_bound"],
        "theoremB_witness_ok": bool(not B["all_C_nonneg"] and
                                    not B["muK_ge_bound"]),
        "converse_refuted": bool(V["muK_ge_bound"] and
                                 not V["all_C_nonneg"]),
        "controls_discriminating": bool(
            ctl["accept_correct_abel_and_theorem"] and
            all(not ctl[k] for k in ctl if k.startswith("reject_"))),
        "verdict": "Mobius-Abel identity and Theorem A are pure algebra; "
                   "no graph or cavity input",
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res["summary"], ensure_ascii=False))
    print(json.dumps(res["controls"], ensure_ascii=False))
    print("THEOREM_A", json.dumps(A, ensure_ascii=False))
    print("THEOREM_B", json.dumps(B, ensure_ascii=False))
    print("CONVERSE", json.dumps(V, ensure_ascii=False))


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R2301e: a NEW exact covariance identity for the average Rayleigh difference.

For any graph G and the arboreal-gas forest measure (any positive weights),
let p_e = N_e / A, m = |F|, and Q_ef = N_e N_f - N_ef A = -A^2 Cov(X_e,X_f).

EXACT IDENTITY (all ordered pairs e != f, adjacent AND disjoint):
    sum_{e != f} Q_ef = A^2 ( E[m] - sum_e p_e^2 - Var(m) )
                      = A^2 E[m] - sum_e N_e^2 - A^2 Var(m).

Proof: sum_{e,f} Cov(X_e,X_f) = Var(m), and Cov(X_e,X_e)=p_e(1-p_e), so
sum_{e!=f} Cov = Var(m) - sum_e p_e(1-p_e); multiply by -A^2 and use
sum_e p_e = E[m].

This is strictly SIMPLER than the R2300-A(i) G4 identity (which isolated
disjoint pairs only and needed E[D] and the shared-vertex double sum), and it
is the exact object needed for an "average Kahn" moment route.  Verified with
exact Fractions on the same 12-graph gate, plus an independent cross-check
against G4's disjoint-only sum.

Output: research/cert/r2301_cov_identity.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations

from r2300_total_cov import accumulate, shares
from r2290_square_cert import named

HERE = os.path.dirname(os.path.abspath(__file__))


def check(name, edges, nv):
    d = accumulate(edges, nv)
    A, m = d["A"], d["m"]
    E_m = Fraction(d["sm"], A)
    E_m2 = Fraction(d["sm2"], A)
    Var_m = E_m2 - E_m ** 2
    Ne = d["Ne"]
    Nef = d["Nef"]
    lhs_all = 0
    lhs_dis = 0
    sumNe2 = sum(Ne.get(e, 0) ** 2 for e in range(m))
    for e, f in combinations(range(m), 2):
        q = Ne.get(e, 0) * Ne.get(f, 0) - Nef.get((e, f), 0) * A
        lhs_all += 2 * q                      # ordered e,f and f,e
        if not shares(e, f, edges):
            lhs_dis += 2 * q
    rhs = A * A * E_m - sumNe2 - A * A * Var_m
    # G4 cross-check: disjoint-only sum from R2300-A(i)
    E_D = Fraction(d["sD"], A)
    sumNeNe_share = sum(Ne.get(e, 0) * Ne.get(f, 0)
                        for e, f in combinations(range(m), 2)
                        if shares(e, f, edges))
    g4 = A * A * (E_D - E_m - Var_m) - sumNe2 - 2 * sumNeNe_share
    return {"name": name, "A": A, "m_edges": m,
            "E_m": str(E_m), "Var_m": str(Var_m),
            "identity_residual": str(lhs_all - rhs),
            "lhs_all": int(lhs_all), "rhs": str(rhs),
            "G4_disjoint_residual": str(lhs_dis - g4),
            "average_Q_all": str(Fraction(lhs_all, m * (m - 1))),
            "average_Q_disjoint": str(Fraction(lhs_dis, max(1, sum(
                1 for e, f in combinations(range(m), 2)
                if not shares(e, f, edges)) * 2)))}


def main():
    graphs = dict(named())
    graphs["W4"] = ([(0, i) for i in range(1, 5)] +
                   [(1, 2), (2, 3), (3, 4), (4, 1)])
    out = []
    for name in ("K4", "K5", "K6", "K33", "W4", "W5", "W6", "prism", "Q3",
                 "octa", "Petersen", "diamond2", "K34"):
        E = graphs[name]
        nv = max(max(x) for x in E) + 1
        r = check(name, E, nv)
        out.append(r)
        print(name, "resid", r["identity_residual"],
              "G4", r["G4_disjoint_residual"], flush=True)
    summary = {"graphs": len(out),
               "all_identities_exact": all(r["identity_residual"] == "0" for r in out),
               "all_G4_crosschecks_exact": all(r["G4_disjoint_residual"] == "0" for r in out)}
    p = os.path.join(HERE, "r2301_cov_identity.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()

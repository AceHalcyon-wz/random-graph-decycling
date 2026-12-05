# -*- coding: utf-8 -*-
"""R2300h: a DECIDABLE necessary condition for Wagner's sign system.

With c_i = (-1)^{b_i}, b_i in F_2, each grouped square has sign-independent
diagonal terms and cross terms 2 c_i c_j.  For each exponent alpha let

    R_alpha = Delta_alpha - (# diagonal hits at alpha),
    P_alpha = cross pairs (i,j) with S + gamma_i + gamma_j = alpha, p=|P_alpha|,
    n1(alpha) = (p - R_alpha/2)/2  = number of pairs with c_i c_j = -1.

NECESSARY conditions for a Wagner sign solution:
  (C1) R_alpha is even and n1(alpha) is an integer with 0 <= n1 <= p;
  (C2) the F_2 linear system  sum_{(i,j) in P_alpha} (b_i + b_j) = n1 mod 2
       is CONSISTENT (Gaussian elimination over GF(2)).

If (C1) or (C2) fails, NO assignment of +-1 signs can produce Delta, i.e.
Wagner's SOS conjecture would be FALSE for that graph/edge pair.  If both
hold, a solution may still fail the cardinality constraints (parity alone is
necessary, not sufficient), but the Ising solver of R2300-A(iv) already found
explicit signs on these instances.

This is a NEW decidable certificate: it converts "search for signs" into a
linear-algebra consistency test over F_2, with exact integer arithmetic.

Output: research/cert/r2300_f2_system.json
"""
import json
import os
from collections import defaultdict
from itertools import combinations

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named
from r2300_wagner_gate import delta_on_H, build_from_groups

HERE = os.path.dirname(os.path.abspath(__file__))


def gf2_consistent(nvars, rows):
    """rows: list of (mask_int, rhs_bit). Return (consistent, rank, contradiction_row)."""
    pivots = {}
    rank = 0
    for mask, rhs in rows:
        while mask:
            k = mask.bit_length() - 1
            if k in pivots:
                pm, pr = pivots[k]
                mask ^= pm
                rhs ^= pr
            else:
                pivots[k] = (mask, rhs)
                rank += 1
                break
        else:
            if rhs:
                return False, rank, (mask, rhs)
    return True, rank, None


def check(name, D):
    m = D["m"]
    target = D["target"]
    diag = dict(D["current0"])
    cross = D["cross"]
    alphas = set(target) | set(diag) | {a for a, _, _ in cross}
    P = defaultdict(list)
    for a, i, j in cross:
        P[a].append((i, j))
    nvars = len(D["spins"])
    rows = []
    c1_fail = []
    for a in sorted(alphas):
        R = target.get(a, 0) - diag.get(a, 0)
        p = len(P.get(a, ()))
        if R % 2 or (p - R // 2) % 2:
            c1_fail.append((a, R, p))
            continue
        n1 = (p - R // 2) // 2
        if n1 < 0 or n1 > p:
            c1_fail.append((a, R, p))
            continue
        mask = 0
        for i, j in P.get(a, ()):
            mask ^= (1 << i) | (1 << j)
        rows.append((mask, n1 % 2))
    ok, rank, contra = gf2_consistent(nvars, rows)
    return {"name": name, "nvars": nvars, "nconstraints": len(rows),
            "C1_failures": len(c1_fail), "C2_consistent": ok,
            "gf2_rank": rank,
            "contradiction": str(contra) if contra else None,
            "first_C1_failures": [list(map(str, x)) for x in c1_fail[:3]]}


def main():
    graphs = {k: named()[k] for k in ("K4", "K5", "K33", "W5", "W6",
                                      "prism", "octa", "Q3", "Petersen", "K34")}
    graphs["W4"] = ([(0, i) for i in range(1, 5)] +
                    [(1, 2), (2, 3), (3, 4), (4, 1)])
    out = []
    for name, E in graphs.items():
        m = len(E)
        nv = max(max(x) for x in E) + 1
        masks = forest_masks(E, nv)
        pairs = list(combinations(range(m), 2))
        dis = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 4]
        adj = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 3]
        sel = dis[:3] + adj[:3]
        rec = {"name": name, "pairs": len(sel), "C1_ok": 0, "C2_ok": 0,
               "fail": []}
        for e, f in sel:
            H = [E[k] for k in range(m) if k not in (e, f)]
            Delta, mm = delta_on_H(E, nv, masks, e, f)
            if not Delta:
                continue
            D = build_from_groups(name, E, nv, e, f, H, Delta)
            r = check(name, D)
            r["e"], r["f"] = e, f
            if r["C1_failures"] == 0:
                rec["C1_ok"] += 1
            if r["C2_consistent"]:
                rec["C2_ok"] += 1
            else:
                rec["fail"].append(r)
        out.append(rec)
        print(name, "C1_ok", rec["C1_ok"], "/", rec["pairs"],
              "C2_ok", rec["C2_ok"], "/", rec["pairs"],
              "fail", len(rec["fail"]), flush=True)
    summary = {"graphs": len(out),
               "pairs": sum(r["pairs"] for r in out),
               "C1_ok": sum(r["C1_ok"] for r in out),
               "C2_ok": sum(r["C2_ok"] for r in out),
               "counterexamples": [r for r in out if r["fail"]][:5]}
    p = os.path.join(HERE, "r2300_f2_system.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False)[:2000], flush=True)


if __name__ == "__main__":
    main()

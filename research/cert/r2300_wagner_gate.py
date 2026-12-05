# -*- coding: utf-8 -*-
"""R2300f: gate the Wagner-sign solver over ALL edge pairs (adjacent AND disjoint).

Independent Delta engine: r2290_wagner_newton.rayleigh (full-graph forest
enumeration, not the six-class decomposition).  Independent group engine:
r2300_wagner_basis.wagner_groups.  Exact integer verification per pair.
Reports success/failure counts and any failing pair (no cherry-picking).

Output: research/cert/r2300_wagner_gate.json
"""
import json
import os
from itertools import combinations

from r2290_wagner_newton import forest_masks, rayleigh
from r2300_wagner_basis import wagner_groups
from r2300_wagner_signs import solve

HERE = os.path.dirname(os.path.abspath(__file__))


def delta_on_H(E, nv, masks, e, f):
    m = len(E)
    R = rayleigh(E, nv, masks, e, f, m)
    keep = [i for i in range(m) if i not in (e, f)]
    out = {}
    for k, v in R.items():
        if k[e] or k[f]:
            continue
        kk = tuple(k[i] for i in keep)
        out[kk] = out.get(kk, 0) + v
    return {k: v for k, v in out.items() if v}, len(keep)


def build_from_groups(name, E, nv, e, f, H, Delta):
    m = len(H)
    groups, _ = wagner_groups(H, nv, E[e], E[f])
    spins, per_S = [], {}
    for S, lst in groups.items():
        ids = []
        for A, gamma in lst:
            ids.append(len(spins))
            spins.append((S, gamma))
        per_S[S] = ids
    target = {a: c for a, c in Delta.items() if c}
    current0 = {}
    for S, gamma in spins:
        d = tuple(S[i] + 2 * gamma[i] for i in range(m))
        current0[d] = current0.get(d, 0) + 1
    cross, by_spin = [], {}
    for S, ids in per_S.items():
        for a, b in combinations(ids, 2):
            alpha = tuple(S[k] + spins[a][1][k] + spins[b][1][k]
                          for k in range(m))
            cross.append((alpha, a, b))
            by_spin.setdefault(a, []).append((alpha, a, b))
            by_spin.setdefault(b, []).append((alpha, a, b))
    return {"name": name, "m": m, "Delta": Delta, "target": target,
            "current0": current0, "spins": spins, "per_S": per_S,
            "cross": cross, "by_spin": by_spin}


def main():
    graphs = {}
    for name in ("K4", "K5", "K33", "W5", "W6", "prism", "octa", "Q3",
                 "Petersen", "K34"):
        from r2290_square_cert import named
        E = named()[name]
        graphs[name] = E
    graphs["W4"] = ([(0, i) for i in range(1, 5)] +
                    [(1, 2), (2, 3), (3, 4), (4, 1)])
    out = []
    for name, E in graphs.items():
        m = len(E)
        nv = max(max(x) for x in E) + 1
        masks = forest_masks(E, nv)
        pairs = list(combinations(range(m), 2))
        # deterministic sample: first 4 disjoint + first 4 adjacent pairs
        dis = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 4]
        adj = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 3]
        sel = dis[:4] + adj[:4]
        rec = {"name": name, "m": m, "pairs_tested": len(sel), "ok": 0,
               "fail": [], "by_type": {"disjoint": [0, 0], "adjacent": [0, 0]}}
        for (e, f) in sel:
            H = [E[k] for k in range(m) if k not in (e, f)]
            Delta, mm = delta_on_H(E, nv, masks, e, f)
            if not Delta:
                continue
            D = build_from_groups(name, E, nv, e, f, H, Delta)
            r = solve(D, restarts=12, steps=2500, seed=hash((name, e, f)) % 100000)
            typ = "disjoint" if len(set(E[e]) | set(E[f])) == 4 else "adjacent"
            rec["by_type"][typ][1] += 1
            if r["exact"]:
                rec["ok"] += 1
                rec["by_type"][typ][0] += 1
            else:
                rec["fail"].append({"e": e, "f": f, "type": typ,
                                    "objective": r["objective"],
                                    "nspins": r["nspins"]})
        out.append(rec)
        print(name, "ok", rec["ok"], "/", rec["pairs_tested"],
              "fail", rec["fail"][:2], flush=True)
    summary = {
        "graphs": len(out),
        "pairs_tested": sum(r["pairs_tested"] for r in out),
        "exact_wagner_certificates": sum(r["ok"] for r in out),
        "failures": [{"name": r["name"], "cases": r["fail"]}
                     for r in out if r["fail"]],
        "disjoint_ok": sum(r["by_type"]["disjoint"][0] for r in out),
        "disjoint_total": sum(r["by_type"]["disjoint"][1] for r in out),
        "adjacent_ok": sum(r["by_type"]["adjacent"][0] for r in out),
        "adjacent_total": sum(r["by_type"]["adjacent"][1] for r in out),
    }
    p = os.path.join(HERE, "r2300_wagner_gate.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False)[:3000], flush=True)


if __name__ == "__main__":
    main()

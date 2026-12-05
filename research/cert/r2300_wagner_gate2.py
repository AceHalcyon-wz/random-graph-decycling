# -*- coding: utf-8 -*-
"""R2300f-2: resumable remainder of the Wagner gate (Q3, Petersen, K34, W4)."""
import json
import os
from itertools import combinations

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named
from r2300_wagner_gate import delta_on_H, build_from_groups
from r2300_wagner_signs import solve

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "r2300_wagner_gate2.json")


def main():
    E4 = ([(0, i) for i in range(1, 5)] +
          [(1, 2), (2, 3), (3, 4), (4, 1)])
    graphs = {k: named()[k] for k in ("Q3", "Petersen", "K34")}
    graphs["W4"] = E4
    out = []
    for name, E in graphs.items():
        m = len(E)
        nv = max(max(x) for x in E) + 1
        masks = forest_masks(E, nv)
        pairs = list(combinations(range(m), 2))
        dis = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 4]
        adj = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 3]
        sel = dis[:2] + adj[:2]
        rec = {"name": name, "m": m, "pairs_tested": len(sel), "ok": 0,
               "fail": []}
        for e, f in sel:
            H = [E[k] for k in range(m) if k not in (e, f)]
            Delta, mm = delta_on_H(E, nv, masks, e, f)
            if not Delta:
                continue
            D = build_from_groups(name, E, nv, e, f, H, Delta)
            r = solve(D, restarts=6, steps=1500, seed=hash((name, e, f)) % 100000)
            if r["exact"]:
                rec["ok"] += 1
            else:
                rec["fail"].append({"e": e, "f": f, "objective": r["objective"]})
        out.append(rec)
        print(name, "ok", rec["ok"], "/", rec["pairs_tested"],
              "fail", rec["fail"], flush=True)
        with open(OUT, "w", encoding="utf-8") as fh:
            json.dump({"detail": out}, fh, ensure_ascii=False, indent=1)
    print("DONE", sum(r["ok"] for r in out), "/",
          sum(r["pairs_tested"] for r in out), flush=True)


if __name__ == "__main__":
    main()

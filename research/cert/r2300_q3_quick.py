# -*- coding: utf-8 -*-
"""R2300j: print the exact Q3 GF(2) inconsistency, no long optimisation."""
import json
import os
from itertools import combinations

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named
from r2300_wagner_gate import delta_on_H, build_from_groups
from r2300_f2_system import check

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    E = named()["Q3"]
    m = len(E)
    nv = max(max(x) for x in E) + 1
    masks = forest_masks(E, nv)
    pairs = list(combinations(range(m), 2))
    dis = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 4]
    adj = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 3]
    sel = dis[:3] + adj[:3]
    out = []
    for e, f in sel:
        H = [E[k] for k in range(m) if k not in (e, f)]
        Delta, mm = delta_on_H(E, nv, masks, e, f)
        D = build_from_groups("Q3", E, nv, e, f, H, Delta)
        r = check("Q3", D)
        r.update({"e": e, "f": f,
                  "type": "disjoint" if len(set(E[e]) | set(E[f])) == 4 else "adjacent",
                  "Delta_neg": sum(1 for v in Delta.values() if v < 0),
                  "Delta_terms": len(Delta),
                  "nS": len(D["per_S"]), "nspins": len(D["spins"]),
                  "ncross": len(D["cross"])})
        out.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, "r2300_q3_quick.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()

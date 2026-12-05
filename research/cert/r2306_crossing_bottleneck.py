# -*- coding: utf-8 -*-
"""R2306b: which positive term absorbs the single negative product D*A00?

For the five-class identity
    Delta = A10*A01 + X*(Z_H - A00) - D*A00
we measure, degree by degree, whether
    (P1) A10*A01                 alone dominates D*A00,
    (P2) X*(Z_H-A00)            alone dominates D*A00,
    (P3) the SUM                 dominates D*A00.
Output: research/cert/r2306_crossing_bottleneck.json
"""
import json
import os
import sys
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from r2306_class_identity import forest_gfs, graph_set, psub, pneg  # noqa: E402
from r2306_univariate_rayleigh import pmul, padd  # noqa: E402


def dominates(p, q):
    n = max(len(p), len(q))
    p = p + (0,) * (n - len(p))
    q = q + (0,) * (n - len(q))
    return all(x >= y for x, y in zip(p, q))


def main():
    rows = []
    for name, (G, nv) in graph_set().items():
        if len(G) > 10:
            continue
        for e, f in list(combinations(range(len(G)), 2))[:8]:
            if set(G[e]) == set(G[f]):
                continue
            H = [G[i] for i in range(len(G)) if i not in (e, f)]
            gf = forest_gfs(H, nv, G[e], G[f])
            A10, A01, A00, X, D, ZH = (gf[k] for k in
                                       ("A10", "A01", "A00", "X", "D", "ZH"))
            neg = pmul(D, A00)
            p1 = pmul(A10, A01)
            p2 = pmul(X, psub(ZH, A00))
            rows.append({"graph": name, "e": e, "f": f,
                         "P1": dominates(p1, neg),
                         "P2": dominates(p2, neg),
                         "P3": dominates(padd(p1, p2), neg),
                         "neg_total": sum(neg),
                         "p1_total": sum(p1), "p2_total": sum(p2),
                         "crossing_total": sum(X),
                         "joint_total": sum(D)})
    s = {"cases": len(rows),
         "P1_alone": sum(r["P1"] for r in rows),
         "P2_alone": sum(r["P2"] for r in rows),
         "P3_sum": sum(r["P3"] for r in rows),
         "P1_or_P2": sum(r["P1"] or r["P2"] for r in rows),
         "crossing_zero": sum(r["crossing_total"] == 0 for r in rows),
         "examples": rows[:20]}
    p = os.path.join(HERE, "r2306_crossing_bottleneck.json")
    json.dump({"summary": s, "detail": rows},
              open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps(s, indent=1)[:1500], flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()

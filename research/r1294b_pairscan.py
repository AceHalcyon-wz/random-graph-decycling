# -*- coding: utf-8 -*-
"""R1294b: systematic pair scan for the two-star factor law.

For a graph N, distinguished edge e, terminals (a,b), and a pair {p,q}, add a
new vertex z with edges zp(x), zq(y) and test

    X(N + {zp, zq}, e; a,b) == (1+x+y)^2 * X(N, e; a,b).

Known exact cases:
  - {p,q} = {a,b}     : Q-absorption (PROVED, R1294-A).
  - {p,q} = {u,v}     : P-absorption (endpoints of e; computationally verified).
This scan maps out the full set of pairs satisfying the law on several graphs,
testing the hypothesis that the law holds exactly on automorphism-orbits of
"distinguished pairs" (e-pair, terminal-pair, parallel/triangle structures ...).

All arithmetic exact (Fractions).  Landing: finiten/r1294b_pairscan.json.
"""
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1294_absorption import X_from_edges  # noqa: E402


def pair_scan(nv, edges, e_idx, a, b, x, y):
    X0 = X_from_edges(nv, edges, e_idx, a, b)
    pred = (1 + x + y) ** 2 * X0
    ok, bad = [], []
    for p in range(nv):
        for q in range(p + 1, nv):
            z = nv
            e2 = list(edges) + [(z, p, x), (z, q, y)]
            X2 = X_from_edges(nv + 1, e2, e_idx, a, b)
            (ok if X2 == pred else bad).append((p, q))
    return ok, bad, X0, pred


def main():
    rng = random.Random(12941)
    graphs = []

    # K_{4,1}+e0
    graphs.append(("K41e0", 5, [(0, 2, Fr(2)), (0, 4, Fr(3)), (1, 4, Fr(1)),
                                (2, 4, Fr(4)), (3, 4, Fr(2))]))
    # K_{4,2}+e0
    nv = 6
    e2 = [(0, 2, Fr(3))]
    for h in (4, 5):
        for i in range(4):
            e2.append((i, h, Fr(rng.randint(1, 4))))
    graphs.append(("K42e0", 6, e2))
    # random n=7 graph with e=(0,2), terminals (1,3)
    nv = 7
    edges = [(0, 2, Fr(2))]
    es = {(0, 2)}
    while len(edges) < 11:
        u = rng.randrange(nv); v = rng.randrange(nv)
        if u == v:
            continue
        key = (min(u, v), max(u, v))
        if key in es:
            continue
        es.add(key)
        edges.append((u, v, Fr(rng.randint(1, 5))))
    graphs.append(("rnd7", 7, edges))

    allrows = []
    for name, nv, edges in graphs:
        for (x, y) in [(Fr(2), Fr(3)), (Fr(1), Fr(5))]:
            ok, bad, X0, pred = pair_scan(nv, edges, 0, 1, 3, x, y)
            row = {"graph": name, "x": str(x), "y": str(y), "X0": str(X0),
                   "holds": [list(t) for t in ok], "fails": [list(t) for t in bad],
                   "n_holds": len(ok), "n_fails": len(bad)}
            allrows.append(row)
            print("%-8s x=%s y=%s  holds=%s fails=%s" % (
                name, x, y, row["holds"], row["fails"]), flush=True)

    # structure flags: which distinguished pairs hold?
    fn = out("finiten", "r1294b_pairscan.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"rows": allrows}, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()

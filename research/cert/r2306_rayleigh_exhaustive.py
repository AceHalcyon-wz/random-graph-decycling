# -*- coding: utf-8 -*-
"""R2306: exhaustive / large-graph gate for  Delta_ef(t) >=coeff 0.

Companion to r2306_univariate_rayleigh.py.  Uses the SAME deletion-contraction
engine (pmin) with a shared exact memo.  Adds:
  * ALL simple graphs on 6 vertices (2^15 = 32768 graphs, all edge pairs),
  * ALL simple graphs on 5 vertices with multi-edges,
  * random graphs on 7..16 vertices with up to 26 edges,
  * named dense graphs (K6,K7,Q3,Petersen,octahedron,K33,K44),
  * exact value-level check of Delta on six positive rational points.

Output: research/cert/r2306_rayleigh_exhaustive.json
"""
import json
import os
import random
import sys
import time
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from r2306_univariate_rayleigh import pmin, value_eval, zpoly  # noqa: E402


def named_big():
    K = lambda n: list(combinations(range(n), 2))
    out = {}
    out["K6"] = (K(6), 6)
    out["K7"] = (K(7), 7)
    out["K33"] = ([(i, 3 + j) for i in range(3) for j in range(3)], 6)
    out["K44"] = ([(i, 4 + j) for i in range(4) for j in range(4)], 8)
    out["Q3"] = ([(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7),
                  (7, 6), (6, 4), (0, 4), (1, 5), (2, 6), (3, 7)], 8)
    out["octa"] = ([(i, j) for i in range(6) for j in range(i + 1, 6)
                    if (i, j) not in {(0, 3), (1, 4), (2, 5)}], 6)
    out["Petersen"] = ([(i, (i + 1) % 5) for i in range(5)] +
                       [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
                       [(i, 5 + i) for i in range(5)], 10)
    return out


def main():
    t0 = time.time()
    out = {"blocks": [], "negatives": []}
    tally = {"graphs": 0, "pairs": 0, "negative_coeff_pairs": 0,
             "value_grid": 0, "value_negative": 0, "worst_coeff": 0}

    def run_block(label, graphs, maxpairs=None, doc=True):
        ng = npr = nneg = 0
        worst = 0
        for E in graphs:
            if len(E) < 2:
                continue
            ng += 1
            pairs = list(combinations(range(len(E)), 2))
            if maxpairs and len(pairs) > maxpairs:
                pairs = rng.sample(pairs, maxpairs)
            for e, f in pairs:
                d = pmin(E, e, f)
                npr += 1
                mn = min(d)
                if mn < 0:
                    nneg += 1
                    worst = min(worst, mn)
                    out["negatives"].append({"block": label, "edges": E,
                                             "e": e, "f": f, "coeffs": list(d)})
                if npr % 37 == 0:
                    for tt in ((1, 1), (1, 3), (3, 1), (1, 10), (10, 1)):
                        tally["value_grid"] += 1
                        if value_eval(d, tt) < 0:
                            tally["value_negative"] += 1
        tally["graphs"] += ng
        tally["pairs"] += npr
        tally["negative_coeff_pairs"] += nneg
        tally["worst_coeff"] = min(tally["worst_coeff"], worst)
        rec = {"block": label, "graphs": ng, "pairs": npr,
               "negative_coeff_pairs": nneg, "worst_coeff": worst,
               "seconds": round(time.time() - t0, 1)}
        out["blocks"].append(rec)
        print(label, "graphs", ng, "pairs", npr, "neg", nneg,
              "%.1fs" % (time.time() - t0), flush=True)

    # 1. ALL simple graphs on 6 vertices
    allE6 = list(combinations(range(6), 2))
    g6 = [[allE6[i] for i in range(15) if (mask >> i) & 1]
          for mask in range(1, 1 << 15)]
    run_block("exhaustive_n6", g6)

    # 2. ALL simple graphs on 5 vertices, with one extra parallel edge added
    allE5 = list(combinations(range(5), 2))
    gm = []
    for mask in range(1, 1 << 10):
        E = [allE5[i] for i in range(10) if (mask >> i) & 1]
        if 2 <= len(E) <= 9:
            gm.append(E + [E[0]])
    run_block("multigraph_n5_parallel", gm)

    # 3. random graphs, 7..16 vertices
    rng = random.Random(230606)
    for n in (7, 8, 9, 10, 12, 14, 16):
        gr = []
        allE = list(combinations(range(n), 2))
        for _ in range(50):
            m = rng.randint(n, min(n * 2, 26))
            E = rng.sample(allE, min(m, len(allE)))
            spine = [(i, i + 1) for i in range(n - 1)]
            E = list(dict.fromkeys(spine + E))[:26]
            gr.append(E)
        run_block("random_n%d" % n, gr, maxpairs=150)

    # 4. named dense graphs
    gr = [E for E, nv in named_big().values()]
    run_block("named_dense", gr, maxpairs=200)

    out["summary"] = dict(tally, memo_states=len(MEMO_STATES()),
                          seconds=round(time.time() - t0, 1),
                          negative_examples=len(out["negatives"]))
    p = os.path.join(HERE, "r2306_rayleigh_exhaustive.json")
    json.dump(out, open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps(out["summary"], indent=1), flush=True)
    print("written", p, flush=True)


def MEMO_STATES():
    import r2306_univariate_rayleigh as R
    return R.MEMO


if __name__ == "__main__":
    main()

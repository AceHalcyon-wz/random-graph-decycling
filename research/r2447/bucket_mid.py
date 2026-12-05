# -*- coding: utf-8 -*-
"""R2447: 桶内 |F| 细分的负值位置分类.
判定: 负值是否全部落在 i=0 或 i=|alpha| 端胞; 中胞 (1<=i<=|alpha|-1) 是否全非负.
并由 Phi 的端胞取值给出 tau_{alpha,0}, tau_{alpha,|alpha|} 的闭式.
"""
import sys
import os
import json
import random
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import zvec, Qof, forests, find, PHI  # noqa

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def cls_of(par, terms):
    u, v, w = terms
    cu, cv, cw = find(par, u), find(par, v), find(par, w)
    return IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]


def run(E, tm):
    E = [tuple(sorted(f)) for f in E]
    n = max([max(f) for f in E] + list(tm)) + 1
    m = len(E)
    fs = forests(E, n)
    tab = {}
    alphacls = {}
    for (m1, pc1, p1) in fs:
        c1 = cls_of(p1, tm)
        for (m2, pc2, p2) in fs:
            c2 = cls_of(p2, tm)
            ph = PHI[c1][c2]
            a = m1 | (m2 << m)
            if a not in alphacls:
                # alpha 作为多重图的终端类: 用 (m1|m2, 计数) 的连通性
                par = list(range(n))
                for i in range(m):
                    b1 = (m1 >> i) & 1
                    b2 = (m2 >> i) & 1
                    for _ in range(b1 + b2):
                        x, y = E[i]
                        rx, ry = find(par, x), find(par, y)
                        if rx != ry:
                            par[rx] = ry
                alphacls[a] = cls_of(par, tm)
            if ph == 0:
                continue
            key = (a, pc1)
            tab[key] = tab.get(key, 0) + ph
    return tab, alphacls


def main():
    random.seed(20261201)
    rep = {"graphs": 0, "cells": 0, "endcells": 0, "midcells": 0,
           "neg_end": 0, "neg_mid": 0, "min_mid": 0, "min_end": 0,
           "end_closed_form_fail": 0, "wit": []}
    cases = []
    n = 5
    allp = list(combinations(range(n), 2))
    for mask in range(1 << len(allp)):
        E = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        if len(E) <= 8:
            cases.append((E, (0, 1, 2)))
    for _ in range(80):
        n2 = random.randint(5, 6)
        ap = list(combinations(range(n2), 2))
        m = random.randint(3, min(len(ap), 9))
        cases.append((sorted(random.sample(ap, m)), tuple(random.sample(range(n2), 3))))

    # 期望: tau_{alpha,0} = Phi_{n, cls alpha}; tau_{alpha,|alpha|} = Phi_{cls alpha, n}
    for E, tm in cases:
        tab, acls = run(E, tm)
        rep["graphs"] += 1
        for (key, val) in tab.items():
            a, i = key
            deg = sum(1 for j in range(len(E)) if ((a >> j) & 1) + ((a >> (j + len(E))) & 1))
            rep["cells"] += 1
            if i == 0:
                rep["endcells"] += 1
                rep["min_end"] = min(rep["min_end"], val)
                if val < 0:
                    rep["neg_end"] += 1
                if val != PHI[0][acls[a]]:
                    rep["end_closed_form_fail"] += 1
            elif i == deg:
                rep["endcells"] += 1
                rep["min_end"] = min(rep["min_end"], val)
                if val < 0:
                    rep["neg_end"] += 1
                if val != PHI[acls[a]][0]:
                    rep["end_closed_form_fail"] += 1
            else:
                rep["midcells"] += 1
                rep["min_mid"] = min(rep["min_mid"], val)
                if val < 0:
                    rep["neg_mid"] += 1
                    if len(rep["wit"]) < 8:
                        rep["wit"].append({"E": [list(f) for f in E], "tm": list(tm),
                                           "i": i, "deg": deg, "cls_alpha": acls[a], "tau": val})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_bucket_mid.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "cells", "endcells", "midcells",
                                          "neg_end", "neg_mid", "min_mid", "min_end",
                                          "end_closed_form_fail"]}, ensure_ascii=False, indent=1))
    print(json.dumps(rep["wit"][:5], ensure_ascii=False)[:900])


if __name__ == "__main__":
    main()

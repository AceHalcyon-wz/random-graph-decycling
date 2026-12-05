# -*- coding: utf-8 -*-
"""R2447: 桶内按 |F| 细分的取号普查 tau_{alpha,i}.
若 tau_{alpha,i} >= 0 全成立, 则由 T_c = (1/2) sum_{alpha,i} tau_{alpha,i} t^{|alpha|}
立得 T_c >=_coeff 0 (即 K). 本脚本判定该细化是否成立并给见证.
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
    for (m1, pc1, p1) in fs:
        c1 = cls_of(p1, tm)
        for (m2, pc2, p2) in fs:
            c2 = cls_of(p2, tm)
            ph = PHI[c1][c2]
            if ph == 0:
                continue
            key = (m1 | (m2 << m), pc1)   # (alpha, |F|)
            tab[key] = tab.get(key, 0) + ph
    return tab


def main():
    random.seed(20261130)
    rep = {"graphs": 0, "cells": 0, "neg": 0, "min": 0, "wit": []}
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
    for E, tm in cases:
        tab = run(E, tm)
        rep["graphs"] += 1
        for (key, val) in tab.items():
            rep["cells"] += 1
            if val < 0:
                rep["neg"] += 1
                rep["min"] = min(rep["min"], val)
                if len(rep["wit"]) < 8:
                    rep["wit"].append({"E": [list(f) for f in E], "tm": list(tm),
                                       "i": key[1], "tau": val})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_bucket_byF.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "cells", "neg", "min"]}, ensure_ascii=False))
    print(json.dumps(rep["wit"][:5], ensure_ascii=False)[:900])


if __name__ == "__main__":
    main()

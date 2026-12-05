# -*- coding: utf-8 -*-
"""R2447: 负桶按 alpha 的森林性/重边/终端类聚合, 与 R2370-A 的非森林并集障碍对接."""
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


def main():
    random.seed(20261202)
    rep = {"graphs": 0, "agg": {}}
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
                a = m1 | (m2 << m)
                tab[a] = tab.get(a, 0) + ph
        rep["graphs"] += 1
        for a, val in tab.items():
            # alpha 的结构
            par = list(range(n))
            doubled = 0
            isforest = True
            for i in range(m):
                cnt = ((a >> i) & 1) + ((a >> (i + m)) & 1)
                if cnt == 2:
                    doubled += 1
                x, y = E[i]
                for _ in range(cnt):
                    rx, ry = find(par, x), find(par, y)
                    if rx == ry:
                        isforest = False
                    else:
                        par[rx] = ry
            ca = cls_of(par, tm)
            key = "(forest=%s,doubled=%s,cls=%d)" % (isforest, doubled > 0, ca)
            d = rep["agg"].setdefault(key, {"pos": 0, "neg": 0, "zero": 0, "sum": 0})
            if val > 0:
                d["pos"] += 1
            elif val < 0:
                d["neg"] += 1
            else:
                d["zero"] += 1
            d["sum"] += val
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_bucket_agg.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for k in sorted(rep["agg"], key=lambda k: -rep["agg"][k]["neg"]):
        print(k, rep["agg"][k])


if __name__ == "__main__":
    main()

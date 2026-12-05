# -*- coding: utf-8 -*-
"""R2447 (corrected): 真正的多重集桶 key = 每边重数 alpha_h in {0,1,2} (三进制编码).
检验:
(c) sum_alpha tau_alpha t^{|alpha|} = 2 T_c;
(a) cl(alpha) in {n,a,b} => tau = 0;  cl(alpha)=c => tau >= 0;
(e) alpha 为森林(多重图无圈) => tau = 0 ?  (若真, 负性完全由非森林桶承担)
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


def buckets3(E, tm):
    E = [tuple(sorted(f)) for f in E]
    n = max([max(f) for f in E] + list(tm)) + 1
    m = len(E)
    fs = forests(E, n)
    tab = {}
    acls = {}
    afor = {}
    for (m1, pc1, p1) in fs:
        c1 = cls_of(p1, tm)
        for (m2, pc2, p2) in fs:
            c2 = cls_of(p2, tm)
            ph = PHI[c1][c2]
            if ph == 0:
                continue
            key = 0
            for i in range(m):
                a_i = ((m1 >> i) & 1) + ((m2 >> i) & 1)
                key = key * 3 + a_i
            tab[key] = tab.get(key, 0) + ph
    # alpha 的结构 (从 key 解码)
    for key in tab:
        a = key
        alpha = [0] * m
        for i in range(m - 1, -1, -1):
            alpha[i] = a % 3
            a //= 3
        par = list(range(n))
        isfor = True
        for i in range(m):
            x, y = E[i]
            for _ in range(alpha[i]):
                rx, ry = find(par, x), find(par, y)
                if rx == ry:
                    isfor = False
                else:
                    par[rx] = ry
        acls[key] = cls_of(par, tm)
        afor[key] = isfor
    return tab, acls, afor, m


def main():
    random.seed(20261205)
    rep = {"graphs": 0, "buckets": 0, "fail_c": 0, "fail_a": 0, "fail_b": 0,
           "forest_buckets": 0, "forest_nonzero": 0, "neg": 0, "min": 0,
           "neg_forest": 0, "neg_nonforest": 0, "wit": []}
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
        tab, acls, afor, m = buckets3(E, tm)
        Eo = [tuple(sorted(f)) for f in E]
        z = zvec(Eo, tm)
        Q = Qof(z)
        rep["graphs"] += 1
        for key, tau in tab.items():
            rep["buckets"] += 1
            ca = acls[key]
            if ca in (0, 1, 2) and tau != 0:
                rep["fail_a"] += 1
            if ca == 3 and tau < 0:
                rep["fail_b"] += 1
            if afor[key]:
                rep["forest_buckets"] += 1
                if tau != 0:
                    rep["forest_nonzero"] += 1
                    if len(rep["wit"]) < 6:
                        rep["wit"].append({"E": [list(f) for f in Eo], "tm": list(tm),
                                           "tau": tau, "cls": ca, "forest": True})
            if tau < 0:
                rep["neg"] += 1
                rep["min"] = min(rep["min"], tau)
                if afor[key]:
                    rep["neg_forest"] += 1
                else:
                    rep["neg_nonforest"] += 1
        # (c)
        deg = {}
        for key, tau in tab.items():
            a = key
            alpha = [0] * m
            for i in range(m - 1, -1, -1):
                alpha[i] = a % 3
                a //= 3
            d = sum(alpha)
            deg[d] = deg.get(d, 0) + tau
        got = [deg.get(k, 0) for k in range(0, (max(deg) + 1) if deg else 1)]
        want = [2 * x for x in Q]
        while got and got[-1] == 0:
            got.pop()
        while want and want[-1] == 0:
            want.pop()
        if got != want:
            rep["fail_c"] += 1
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_buckets3.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "buckets", "fail_c", "fail_a", "fail_b",
                                          "forest_buckets", "forest_nonzero", "neg", "min",
                                          "neg_forest", "neg_nonforest"]}, ensure_ascii=False, indent=1))
    print(json.dumps(rep["wit"][:4], ensure_ascii=False)[:800])


if __name__ == "__main__":
    main()

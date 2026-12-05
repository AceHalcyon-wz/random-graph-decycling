# -*- coding: utf-8 -*-
"""R2447: 桶级 tau_alpha 的取号结构与负桶分类.
tau_alpha = sum_{(F,G): F uplus G = alpha} Phi_{cl F, cl G};
T_c = (1/2) sum_alpha tau_alpha t^{|alpha|}  (对称化因子 1/2, R2312-A 的 z^T Phi z / 2).
本脚本: (a) 核对 1/2 因子; (b) 负桶按结构不变量分类.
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


def alpha_stats(m1, m2, m, edges, terms, n):
    """alpha = F⊎G 作为多重图的结构不变量."""
    par = list(range(n))
    doubled = 0
    ecount = 0
    ok = True
    for i in range(m):
        b1 = (m1 >> i) & 1
        b2 = (m2 >> i) & 1
        cnt = b1 + b2
        if cnt == 0:
            continue
        ecount += cnt
        if cnt == 2:
            doubled += 1
        x, y = edges[i]
        for _ in range(cnt):
            rx, ry = find(par, x), find(par, y)
            if rx == ry:
                ok = False
            else:
                par[rx] = ry
    # 分量数
    comps = len({find(par, t) for t in range(n)})
    cls = cls_of(par, terms)
    return {"deg": ecount, "doubled": doubled, "forest": ok,
            "cls_alpha": cls, "comps": comps}


def main():
    random.seed(20261129)
    rep = {"graphs": 0, "sum_fail": 0, "buckets": 0, "neg": 0, "min_tau": 0,
           "neg_structure": {}, "pos_structure": {}, "witness": []}
    cases = []
    n = 5
    allp = list(combinations(range(n), 2))
    for mask in range(1 << len(allp)):
        E = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        if len(E) <= 8:
            cases.append((E, (0, 1, 2)))
    for _ in range(60):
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
        meta = {}
        for (m1, pc1, p1) in fs:
            c1 = cls_of(p1, tm)
            for (m2, pc2, p2) in fs:
                c2 = cls_of(p2, tm)
                ph = PHI[c1][c2]
                if ph == 0:
                    continue
                key = (m1 | (m2 << m), pc1 + pc2)
                tab[key] = tab.get(key, 0) + ph
                if key not in meta:
                    meta[key] = alpha_stats(m1, m2, m, E, tm, n)
        rep["graphs"] += 1
        # 1/2 因子核对: T_c = (1/2) sum_alpha tau_alpha t^deg
        degsum = {}
        for (key, val) in tab.items():
            degsum[key[1]] = degsum.get(key[1], 0) + val
        got = [degsum.get(d, 0) // 2 if degsum.get(d, 0) % 2 == 0 else degsum.get(d, 0) / 2
               for d in range(0, (max(degsum) + 1) if degsum else 1)]
        want = list(Qof(zvec(E, tm)))
        while got and got[-1] == 0:
            got.pop()
        while want and want[-1] == 0:
            want.pop()
        if [float(x) for x in got] != [float(x) for x in want]:
            rep["sum_fail"] += 1
        for (key, val) in tab.items():
            rep["buckets"] += 1
            st = meta[key]
            sig = (st["deg"], st["doubled"], st["forest"], st["cls_alpha"], st["comps"])
            s = "neg" if val < 0 else ("pos" if val > 0 else "zero")
            rep["neg_structure"].setdefault(s, {})
            k = str(sig)
            rep["neg_structure"][s][k] = rep["neg_structure"][s].get(k, 0) + 1
            if val < 0:
                rep["neg"] += 1
                rep["min_tau"] = min(rep["min_tau"], val)
                if len(rep["witness"]) < 8:
                    rep["witness"].append({"E": [list(f) for f in E], "tm": list(tm),
                                           "tau": val, "sig": list(sig)})
    # 精简: 只留计数
    rep["neg_structure"] = {s: {"n_sig": len(d), "count": sum(d.values()),
                                "top": sorted(d.items(), key=lambda kv: -kv[1])[:6]}
                            for s, d in rep["neg_structure"].items()}
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_bucket_structure.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "sum_fail", "buckets", "neg", "min_tau"]},
                     ensure_ascii=False, indent=1))
    for s in rep["neg_structure"]:
        print(s, rep["neg_structure"][s]["n_sig"], rep["neg_structure"][s]["count"])
        for kv in rep["neg_structure"][s]["top"][:4]:
            print("   ", kv)
    print(json.dumps(rep["witness"][:3], ensure_ascii=False)[:800])


if __name__ == "__main__":
    main()

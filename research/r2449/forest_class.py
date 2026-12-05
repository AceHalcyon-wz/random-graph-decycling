# -*- coding: utf-8 -*-
"""R2449: 森林多重集桶的完整分类 (Y-分解 + 容斥).
alpha 为森林时: cl in {n,a,b} => tau=0; cl=c => tau = 2(2^N - 2^{N-|P_uw|});
cl=e => tau = 0 (q=0) 或 2^{q+1}-4 (q>=1), q = dist(median, v).
"""
import sys
import os
import json
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import forests, find, PHI  # noqa

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def cls_of(par, terms):
    u, v, w = terms
    cu, cv, cw = find(par, u), find(par, v), find(par, w)
    return IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]


def tau_forest(E, tm):
    """alpha = 整个森林 E; 返回 tau (对所有分裂求和)."""
    E = [tuple(sorted(f)) for f in E]
    n = max([max(f) for f in E] + list(tm)) + 1
    m = len(E)
    fs = forests(E, n)
    tot = 0
    for (m1, pc1, p1) in fs:
        c1 = cls_of(p1, tm)
        for (m2, pc2, p2) in fs:
            if (m1 & m2) != 0:
                continue
            if (m1 | m2) != (1 << m) - 1:
                continue
            tot += PHI[c1][cls_of(p2, tm)]
    return tot


def ytree(p, q, r):
    """中心 m, 三臂到 u (长 p), v (长 q), w (长 r); 返回 (顶点数, 边, 终端)."""
    edges = []
    nxt = 1
    m = 0
    ends = {}
    for (L, name) in [(p, "u"), (q, "v"), (r, "w")]:
        cur = 0
        for _ in range(L):
            edges.append((cur, nxt))
            cur = nxt
            nxt += 1
        ends[name] = cur
    return nxt, edges, (ends["u"], ends["v"], ends["w"])


def main():
    rep = {"cases": 0, "fail": 0, "rows": []}
    for p in range(0, 4):
        for q in range(0, 4):
            for r in range(0, 4):
                if p + q + r == 0:
                    continue
                n, E, tm = ytree(p, q, r)
                tau = tau_forest(E, tm)
                N = p + q + r
                cl = None
                # 计算 cl(alpha)
                par = list(range(n))
                for (x, y) in E:
                    rx, ry = find(par, x), find(par, y)
                    if rx != ry:
                        par[rx] = ry
                cl = cls_of(par, tm)
                if cl == 0:
                    pred = 0
                elif cl == 3:
                    pred = 2 * (2 ** N - 2 ** (N - (p + r)))
                else:
                    if q == 0:
                        pred = 0
                    else:
                        pred = 2 ** (q + 1) - 4
                rep["cases"] += 1
                ok = (tau == pred)
                if not ok:
                    rep["fail"] += 1
                rep["rows"].append({"p": p, "q": q, "r": r, "cl": cl, "tau": tau, "pred": pred, "ok": ok})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2449_forest_class.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print("cases", rep["cases"], "fail", rep["fail"])
    for row in rep["rows"]:
        if not row["ok"]:
            print("FAIL", row)
    good = [r for r in rep["rows"] if r["cl"] == 4]
    print("cl=e rows:", [(r["p"], r["q"], r["r"], r["tau"], r["pred"]) for r in good][:8])


if __name__ == "__main__":
    main()

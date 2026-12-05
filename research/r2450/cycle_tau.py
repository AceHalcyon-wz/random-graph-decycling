# -*- coding: utf-8 -*-
"""R2450: 单个圈桶 tau(alpha) 的闭式 (alpha = C_l, 三终端把圈分成三段弧 a,b,c).
合法着色 = 两个色类都不同时含整圈 => 2^l - 2 个.
cl(S) 由 (S 是否整含弧) 决定; 用状态枚举求 tau 并与 2^m 暴力对撞.
"""
import sys
import os
import json

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import forests, find, PHI  # noqa

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def cls_from(uv, vw, uw):
    if uv and vw:
        return 4
    return IDX[(1 if uv else 0, 1 if vw else 0, 1 if uw else 0)]


def cycle_with_arcs(a, b, c):
    """圈: u --(a)-- v --(b)-- w --(c)-- u; 返回 (n, edges, terminals, arcs)."""
    # 顶点: u=0, v=a, w=a+b
    n = a + b + c
    edges = []
    for i in range(n):
        edges.append((i, (i + 1) % n))
    u, v, w = 0, a, a + b
    return n, edges, (u, v, w), (a, b, c)


def tau_bruteforce(n, edges, tm):
    m = len(edges)
    fs = forests(edges, n)
    ok = {}
    for (mask, pc, par) in fs:
        u, v, w = tm
        cu, cv, cw = find(par, u), find(par, v), find(par, w)
        ok[mask] = IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]
    full = (1 << m) - 1
    tot = 0
    for m1, c1 in ok.items():
        m2 = full ^ m1
        if m2 in ok:
            tot += PHI[c1][ok[m2]]
    return tot


def tau_status(a, b, c):
    """状态枚举: 每段弧 S 侧状态 in {full, empty, proper}."""
    res = 0
    for sa in ("f", "e", "p"):
        for sb in ("f", "e", "p"):
            for sc in ("f", "e", "p"):
                # 权重
                wgt = 1
                for (st, L) in ((sa, a), (sb, b), (sc, c)):
                    if st == "f" or st == "e":
                        wgt *= 1
                    else:
                        wgt *= (2 ** L - 2)
                        if 2 ** L - 2 == 0:
                            wgt = 0
                if wgt == 0:
                    continue
                # 排除 F 含整圈 / G 含整圈
                if sa == sb == sc == "f":
                    continue
                if sa == sb == sc == "e":
                    continue
                # F=S: uv iff arc a full; vw iff b full; uw iff (a&b full) or c full
                A = (sa == "f"); B = (sb == "f"); C = (sc == "f")
                fuv = A or (B and C); fvw = B or (A and C); fuw = C or (A and B)
                cf = cls_from(fuv, fvw, fuw)
                A2 = (sa == "e"); B2 = (sb == "e"); C2 = (sc == "e")
                guv = A2 or (B2 and C2); gvw = B2 or (A2 and C2); guw = C2 or (A2 and B2)
                cg = cls_from(guv, gvw, guw)
                res += wgt * PHI[cf][cg]
    return res


def main():
    rep = {"cases": 0, "mismatch": 0, "min": None, "rows": []}
    for L in range(2, 9):
        for a in range(1, L):
            for b in range(1, L - a):
                c = L - a - b
                if c < 1:
                    continue
                n, E, tm, arcs = cycle_with_arcs(a, b, c)
                t1 = tau_bruteforce(n, E, tm)
                t2 = tau_status(a, b, c)
                rep["cases"] += 1
                if t1 != t2:
                    rep["mismatch"] += 1
                    rep["rows"].append({"a": a, "b": b, "c": c, "brute": t1, "formula": t2})
                rep["min"] = t1 if rep["min"] is None else min(rep["min"], t1)
                rep["rows"].append({"a": a, "b": b, "c": c, "tau": t1})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2450_cycle_tau.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print("cases", rep["cases"], "mismatch", rep["mismatch"], "min", rep["min"])
    # 打印小表
    seen = {}
    for r in rep["rows"]:
        if "tau" in r:
            seen.setdefault((r["a"], r["b"], r["c"]), r["tau"])
    for k in sorted(seen)[:40]:
        print(k, seen[k])


if __name__ == "__main__":
    main()

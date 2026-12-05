# -*- coding: utf-8 -*-
"""R1515-A：割点分解与"死枝"乘法引理（终端全在一侧的割点分量）。

引理（待验）：设 U = U1 ∪ U2，U1 ∩ U2 = {v}（单点粘贴），终端 g,a,b ∈ V(U2)。
则 S(U;g,a,b) = S(U2;g,a,b) * F(U1)，其中 F(X) = #(A,B) 边二染色使 A,B 皆森林（= 2-森林染色总数）。
推论：终端全在一侧时，把无终端的附着部分剪掉，符号不变（F>=0）。
另验：F 在块分解上乘性、S 在块链上的转移结构读数。

独立引擎：DFS+回滚 DSU 枚举 2^m（含平行边，按有标号边副本约定）。
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

ROOT = Path(r"D:\Users\15272\Desktop\AI4MATH")

# ---------------------------------------------------------------- 引擎
class DSU:
    __slots__ = ("p",)

    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return False
        self.p[ry] = rx
        return True


TYPES = ("S", "T1", "T2", "P", "I")


def ttype(dsu, g, a, b):
    x = dsu.find(g) == dsu.find(a)
    y = dsu.find(g) == dsu.find(b)
    z = dsu.find(a) == dsu.find(b)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def eta(ta, tb):
    if ta == "S" and tb == "I":
        return 1
    if ta == "T1" and tb == "T2":
        return -1
    if ta == "P" and tb != "I":
        return -1
    return 0


def analyze(n, E, g, a, b):
    """返回 dict: S, F, buckets, EtaByPair。E 为边列表（允许多重边/环）。"""
    m = len(E)
    S = 0
    F = 0
    buckets = {}
    for mask in range(1 << m):
        A, B = DSU(n), DSU(n)
        ok = True
        for i, (u, w) in enumerate(E):
            if (mask >> i) & 1:
                if not A.union(u, w):
                    ok = False
                    break
            else:
                if not B.union(u, w):
                    ok = False
                    break
        if not ok:
            continue
        F += 1
        ta, tb = ttype(A, g, a, b), ttype(B, g, a, b)
        buckets[(ta, tb)] = buckets.get((ta, tb), 0) + 1
        S += eta(ta, tb)
    if g == a or a == b or g == b:
        S = 0  # 退化口径（不参与判决）
    return {"S": S, "F": F, "buckets": {f"{k[0]}{k[1]}": v for k, v in buckets.items()}}


def rand_graph(n, m, mult=False, rng=None):
    rng = rng or random.Random()
    out = []
    seen = set()
    while len(out) < m:
        u, w = rng.randrange(n), rng.randrange(n)
        if u == w:
            continue
        if not mult:
            key = (min(u, w), max(u, w))
            if key in seen:
                continue
            seen.add(key)
        out.append((u, w))
    return out


def glue(n2, E2, n1, E1):
    """U2 顶点 0..n2-1；v=0 为粘贴点；U1 顶点映射到 n2 + i，其中 n2+0 与 U2 的 0 相同。"""
    E = list(E2)
    for (u, w) in E1:
        uu = 0 if u == 0 else n2 + u - 1
        ww = 0 if w == 0 else n2 + w - 1
        E.append((uu, ww))
    return E, n2 + n1 - 1


def test_deadb_ranch(n_tests=200, seed=7):
    rng = random.Random(seed)
    bad = 0
    rows = []
    for t in range(n_tests):
        n2 = rng.choice([4, 5, 6, 7])
        n1 = rng.choice([3, 4, 5])
        m2 = rng.randint(n2 - 1, min(n2 * (n2 - 1) // 2, n2 + 3))
        E2 = rand_graph(n2, m2, mult=False, rng=rng)
        if not E2:
            continue
        m1 = rng.randint(1, min(n1 * (n1 - 1) // 2, n1 + 2))
        E1 = rand_graph(n1, m1, mult=False, rng=rng)
        if not E1:
            continue
        v = rng.randrange(n2)  # 粘贴点
        # 把 E2 的顶点标签平移：让粘贴点为 0
        perm = [v] + [x for x in range(n2) if x != v]
        idx = {x: i for i, x in enumerate(perm)}
        E2r = [(idx[u], idx[w]) for (u, w) in E2]
        n = n2 + n1 - 1
        E, nn = glue(n2, E2r, n1, E1)
        assert nn == n
        # 终端全在 U2 侧（顶点 1..n2-1 里取三个互异点）
        cand = list(range(0, n2))
        if len(cand) < 3:
            continue
        g, a, b = rng.sample(cand, 3)
        r_big = analyze(n, E, g, a, b)
        r_small = analyze(n2, E2r, g, a, b)
        f1 = analyze(n1, E1, 0, 1, 2)["F"] if n1 >= 3 else 0
        pred = r_small["S"] * f1
        if r_big["S"] != pred:
            bad += 1
            rows.append({"case": t, "n2": n2, "n1": n1, "E2": E2r, "E1": E1,
                         "term": [g, a, b], "S": r_big["S"], "S2": r_small["S"],
                         "F1": f1, "pred": pred})
    return {"tests": n_tests, "bad": bad, "examples": rows[:10]}


def test_cut_split(n_tests=120, seed=11):
    """终端跨割点：g 在 U1 侧（粘贴点为 0），a,b 在 U2 侧。记录 S 与两侧局部读数。"""
    rng = random.Random(seed)
    rows = []
    pos = 0
    for t in range(n_tests):
        n2 = rng.choice([4, 5, 6])
        n1 = rng.choice([4, 5, 6])
        m2 = rng.randint(n2 - 1, min(n2 * (n2 - 1) // 2, n2 + 2))
        E2 = rand_graph(n2, m2, rng=rng)
        m1 = rng.randint(n1 - 1, min(n1 * (n1 - 1) // 2, n1 + 2))
        E1 = rand_graph(n1, m1, rng=rng)
        if not E1 or not E2:
            continue
        n = n2 + n1 - 1
        E, nn = glue(n2, E2, n1, E1)
        # g 在 U1 侧（映射后顶点 0 是粘贴点；U1 非粘贴点 = n2..n-1）
        g = rng.randrange(n2, n)
        # a,b 在 U2 侧非粘贴点
        cand = [x for x in range(1, n2)]
        if len(cand) < 2:
            continue
        a, b = rng.sample(cand, 2)
        r = analyze(n, E, g, a, b)
        if r["S"] > 0:
            pos += 1
        rows.append({"case": t, "n1": n1, "n2": n2, "E1": E1, "E2": E2,
                     "g": g, "ab": [a, b], "S": r["S"], "F": r["F"],
                     "S1": analyze(n1, E1, 0, 1, 2)["S"], "S2": analyze(n2, E2, 1, 2, 3)["S"] if n2 >= 4 else None})
    return {"tests": n_tests, "pos": pos, "rows": rows}


def main():
    out = {}
    out["dead_branch"] = test_deadb_ranch()
    out["cut_split"] = test_cut_split()
    p = ROOT / "research" / "r1515a_cuts.json"
    p.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    print("dead_branch: tests=%d bad=%d" % (out["dead_branch"]["tests"], out["dead_branch"]["bad"]))
    print("cut_split: tests=%d pos=%d" % (out["cut_split"]["tests"], out["cut_split"]["pos"]))
    # 打印 cut_split 的 S 值分布
    svals = sorted(r["S"] for r in out["cut_split"]["rows"])
    print("cut_split S values:", svals[:15], "...", svals[-10:])


if __name__ == "__main__":
    main()
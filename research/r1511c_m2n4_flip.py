# -*- coding: utf-8 -*-
"""R1511-C: m=2n-4 的「跨块 B 边翻转」双计数结构（Lead 侧，GAP-60 攻坚）。

设定：m = 2n-4 时每个合法二染满足 comps(A)+comps(B)=4。
已知（R1502-A）：S = -(c_PS + c_PP) <= 0，核心恒等式
    c_SI = c_T1T2 + c_T1P + c_T2P     (有序口径，等价 c_SI = c_T1T2 + c_PT1 + c_PT2).
本脚本检验一个比 R1509-D（存在性）更强的「双计数」猜想：
  (F1) 每个 (S,I) 染色恰有 2 条跨 A 块的 B 边；
  (F2) 每条这样的边翻转（B->A）后落在 RHS 目标类
       RHS-ordered = {(T1,T2),(T2,T1),(P,T1),(P,T2)}   （P,P 不落）；
  (F3) 每条 RHS 目标染色恰有 2 个 (SI 染色, 跨块边) 原像。
若 F1-F3 成立则恒等式由 2-正则双计数立即给出。

用法: python research/r1511c_m2n4_flip.py [named|rand|all]
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1511a_split_lab import DSU, eta, typ_of  # noqa: E402

RHS = {("T1", "T2"), ("T2", "T1"), ("P", "T1"), ("P", "T2")}


def enum_valid(n, edges):
    m = len(edges)
    dA, dB = DSU(n), DSU(n)
    out = []

    def dfs(i, mask):
        if i == m:
            out.append(mask)
            return
        u, v = edges[i]
        s = dA.snap()
        if dA.union(u, v):
            dfs(i + 1, mask | (1 << i))
        dA.roll(s)
        s = dB.snap()
        if dB.union(u, v):
            dfs(i + 1, mask)
        dB.roll(s)

    dfs(0, 0)
    return out


def comp_id(n, edges, mask):
    d = DSU(n)
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            d.union(u, v)
    root = {}
    out = []
    for v in range(n):
        r = d.find(v)
        if r not in root:
            root[r] = len(root)
        out.append(root[r])
    return out


def types_of(n, edges, mask, g, a, b):
    d = DSU(n)
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            d.union(u, v)
    ta = typ_of(d, g, a, b)
    d2 = DSU(n)
    for i, (u, v) in enumerate(edges):
        if not (mask >> i & 1):
            d2.union(u, v)
    tb = typ_of(d2, g, a, b)
    return ta, tb


def analyze_m2n4(n, edges, tris=None):
    assert len(edges) == 2 * n - 4, (len(edges), n)
    valid = enum_valid(n, edges)
    out = {}
    if tris is None:
        tris = list(itertools.permutations(range(n), 3))
    # 逐三元组
    for tri in tris:
        g, a, b = tri
        C = Counter()
        SI = []
        for mask in valid:
            ta, tb = types_of(n, edges, mask, g, a, b)
            C[(ta, tb)] += 1
            if ta == "S" and tb == "I":
                SI.append(mask)
        # F1: 每个 SI 恰 2 条跨 A 块 B 边；F2: 翻转落 RHS
        deg = Counter()
        f2_ok = 0
        f2_bad = Counter()
        images = Counter()
        for mask in SI:
            cid = comp_id(n, edges, mask)
            cross = []
            for i, (u, v) in enumerate(edges):
                if not (mask >> i & 1) and cid[u] != cid[v]:
                    cross.append(i)
            deg[len(cross)] += 1
            for i in cross:
                m2 = mask | (1 << i)
                ta, tb = types_of(n, edges, m2, g, a, b)
                if (ta, tb) in RHS:
                    f2_ok += 1
                    images[m2] += 1
                else:
                    f2_bad[(ta, tb)] += 1
        # F3: RHS 目标 / 原像数
        pre = Counter(images.values())
        out[tri] = dict(nSI=len(SI), deg=dict(deg), f2_ok=f2_ok,
                        f2_bad=dict(f2_bad), pre=dict(pre),
                        cSI=C[("S", "I")], cT1T2=C[("T1", "T2")],
                        cT2T1=C[("T2", "T1")], cPT1=C[("P", "T1")],
                        cPT2=C[("P", "T2")], cPP=C[("P", "P")],
                        cPS=C[("P", "S")],
                        n_targets=sum(1 for k in C if k in {("T1", "T2"), ("T2", "T1"),
                                                           ("P", "T1"), ("P", "T2")})
                        )
    return out


def report(tag, n, edges, tris):
    res = analyze_m2n4(n, edges, tris)
    si = sum(r["nSI"] for r in res.values())
    degs = Counter()
    for r in res.values():
        for k, v in r["deg"].items():
            degs[k] += v
    bad = Counter()
    for r in res.values():
        for k, v in r["f2_bad"].items():
            bad[k] += v
    pre = Counter()
    for r in res.values():
        for k, v in r["pre"].items():
            pre[k] += v
    ok_ident = sum(1 for r in res.values()
                   if 2 * r["cSI"] == 2 * (r["cT1T2"] + r["cPT1"] + r["cPT2"])
                   or r["cSI"] == r["cT1T2"] + r["cPT1"] + r["cPT2"])
    print(f"{tag} n={n} m={len(edges)} tris={len(res)} SI={si} "
          f"crossdeg={dict(degs)} f2_bad={dict(bad)} preimage_dist={dict(pre)} "
          f"ident_ok={ok_ident}/{len(res)}")
    return res


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "named"
    if mode in ("named", "all"):
        K4 = list(itertools.combinations(range(4), 2))
        K5 = list(itertools.combinations(range(5), 2))
        # m = 2n-4: n=4:m=4 (C4), n=5:m=6, n=6:m=8, n=7:m=10, n=8:m=12(Q3)
        cases = [("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
                 ("K4", 4, K4)]  # K4 m=6 != 4 -> 排除
        cases = [("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)])]
        # n=5, m=6: 取 K5 删 4 条边 的若干图
        rng = random.Random(5)
        for t in range(4):
            E = random.sample(K5, 6)
            E = [tuple(sorted(e)) for e in E]
            # 连通性检查
            d = DSU(5)
            for u, v in E:
                d.union(u, v)
            if len({d.find(v) for v in range(5)}) == 1:
                cases.append((f"n5m6_#{t}", 5, sorted(E)))
        Q3 = sorted({tuple(sorted((i, i ^ (1 << k)))) for i in range(8) for k in range(3)})
        cases.append(("Q3", 8, Q3))
        for tag, n, E in cases:
            if len(E) != 2 * n - 4:
                continue
            tris = list(itertools.permutations(range(n), 3))
            report(tag, n, E, tris)
    if mode in ("rand", "all"):
        rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
        for n in (6, 7, 8):
            for t in range(3):
                m = 2 * n - 4
                E = set()
                tries = 0
                while len(E) < m and tries < 20000:
                    tries += 1
                    u, v = rng.sample(range(n), 2)
                    E.add((min(u, v), max(u, v)))
                if len(E) != m:
                    continue
                E = sorted(E)
                tris = list(itertools.permutations(range(n), 3))
                report(f"rand n={n} t={t}", n, E, tris)


if __name__ == "__main__":
    main()
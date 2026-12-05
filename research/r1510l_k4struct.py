# -*- coding: utf-8 -*-
"""R1510-L (v2): m=2n-4 的 (S,I) 染色微观结构与单边转移负像 (Lead 独立探针).

与 v1 的区别：直接按边集枚举（不用 (P,Q) 去重），因为 (P,Q) 不决定 A/B 边分配，
而单边转移需要真实边集。

新陈述候选（可独立复核）：
  L-1. 任意合法二染: |part(A)|+|part(B)| = 2n-m  (恒等式, 逐染色)
  L-2. m=2n-4 的每条 (S,I) 染色: c(A)=3, B=生成树, 跨 A 分量的 B 边数 q = 2 (3 点路径)
       —— 若为真则 R1501-B"实测 Q3 上 q=5-6"是错的（或是别的量）。
  L-3. 中位终端 mid∈{g,a,b}; 对两条跨边各做 {不换色, 换色} 四种转移，恰有 2 个像 η=-1：
       mid=a -> 两个 (P,T1)；mid=g -> 两个 (T1,T2)；mid=b -> 两个 (P,T2)。
  L-4. 目标类每个染色被上述 2c_SI 个负像覆盖了几次（1 次/2 次/0 次）→ 决定双射形态。

输出 research/r1510l_k4struct.json
"""
from __future__ import annotations

import itertools
import json
import os
import sys
from collections import defaultdict

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "r1510l_k4struct.json")


class RDSU:
    __slots__ = ("p", "sz", "h")

    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n
        self.h = []

    def find(self, x):
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.sz[ra] > self.sz[rb]:
            ra, rb = rb, ra
        self.p[ra] = rb
        self.sz[rb] += self.sz[ra]
        self.h.append((ra, rb))
        return True

    def snap(self):
        return len(self.h)

    def roll(self, k):
        while len(self.h) > k:
            ra, rb = self.h.pop()
            self.sz[rb] -= self.sz[ra]
            self.p[ra] = ra


def partitions_of(n, emask, edges):
    d = RDSU(n)
    for i, (u, v) in enumerate(edges):
        if emask >> i & 1:
            assert d.union(u, v), "forest check failed"
    return tuple(d.find(v) for v in range(n))


def ttype(P, g, a, b):
    x = P[g] == P[a]
    y = P[g] == P[b]
    z = P[a] == P[b]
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
    return ((1 if ta == "S" else 0) * (1 if tb == "I" else 0)
            - (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0)
            - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0)))


def ncomp(P):
    return len(set(P))


def enumerate_legit(n, edges):
    """返回 [(Amask, Bmask)]，全部合法二染（每个边独立二选一，剪枝非法）。"""
    m = len(edges)
    dA, dB = RDSU(n), RDSU(n)
    out = []

    def dfs(i, am, bm):
        if i == m:
            out.append((am, bm))
            return
        u, v = edges[i]
        s = dA.snap()
        if dA.union(u, v):
            dfs(i + 1, am | (1 << i), bm)
        dA.roll(s)
        s = dB.snap()
        if dB.union(u, v):
            dfs(i + 1, am, bm | (1 << i))
        dB.roll(s)

    dfs(0, 0, 0)
    return out


def analyze(n, edges, g, a, b, tag, collect_all=False):
    m = len(edges)
    k2 = 2 * n - m
    legs = enumerate_legit(n, edges)
    out = dict(tag=tag, n=n, m=m, k2=k2, tri=(g, a, b), legit=len(legs))
    rows = []
    tcount = defaultdict(int)
    rank_bad = 0
    qhist = defaultdict(int)
    for (am, bm) in legs:
        PA = partitions_of(n, am, edges)
        PB = partitions_of(n, bm, edges)
        if ncomp(PA) + ncomp(PB) != k2:
            rank_bad += 1
        tA, tB = ttype(PA, g, a, b), ttype(PB, g, a, b)
        tcount[(tA, tB)] += 1
        # 跨 A 分量的边（= 必为 B 边）
        pa = list(PA)
        cross = [i for i, (u, v) in enumerate(edges) if pa[u] != pa[v]]
        qhist[len(cross)] += 1
        if tA == "S" and tB == "I":
            blocksA = defaultdict(list)
            for v in range(n):
                blocksA[PA[v]].append(v)
            bid = [PA[v] for v in range(n)]
            qedges = [(bid[u], bid[v], i) for i, (u, v) in enumerate(edges) if bid[u] != bid[v]]
            midterm = None
            if len(blocksA) == 3 and len(qedges) == 2:
                deg = defaultdict(int)
                for (x, y, i) in qedges:
                    deg[x] += 1
                    deg[y] += 1
                mid = [x for x in deg if deg[x] == 2]
                if len(mid) == 1:
                    for T, tv in ((g, "g"), (a, "a"), (b, "b")):
                        if bid[T] == mid[0]:
                            midterm = tv
            cands = []
            for (x, y, ei) in qedges:
                for sw in (0, 1):
                    if sw == 0:
                        A2 = am | (1 << ei)
                        B2 = bm & ~(1 << ei)
                    else:
                        A2 = bm & ~(1 << ei)
                        B2 = am | (1 << ei)
                    try:
                        P2 = partitions_of(n, A2, edges)
                        Q2 = partitions_of(n, B2, edges)
                    except AssertionError:
                        continue
                    t1, t2 = ttype(P2, g, a, b), ttype(Q2, g, a, b)
                    cands.append((f"e{ei}_s{sw}", t1, t2, eta(t1, t2),
                                  tuple(sorted((int(v) for v in P2))), tuple(sorted(int(v) for v in Q2))))
            rows.append(dict(am=am, bm=bm, PA=PA, PB=PB, midterm=midterm,
                             q=len(qedges), nblkA=len(blocksA), cands=cands))
    out["rank_bad"] = rank_bad
    out["qhist"] = {str(k): v for k, v in sorted(qhist.items())}
    out["type_count"] = {f"{t1}{t2}": v for (t1, t2), v in sorted(tcount.items())}
    out["S"] = sum(v * eta(t.split("|")[0], t.split("|")[1]) if "|" in t else
                   v * eta(t[:1] if t[:2] not in ("T1", "T2") else t[:2],
                           t[2:] if t[:2] in ("T1", "T2") else t[1:]) for t, v in tcount.items())
    # 上式太绕，直接用 eta 表重算
    S = 0
    for (t1, t2), v in tcount.items():
        S += v * eta(t1, t2)
    out["S"] = S
    c = lambda t1, t2: tcount.get((t1, t2), 0)
    out["delta"] = c("S", "I") - c("P", "T1") - c("P", "T2") - c("T1", "T2")
    out["cPS"], out["cPP"], out["cSI"] = c("P", "S"), c("P", "P"), c("S", "I")
    out["cT1T2"], out["cPt1"], out["cPt2"] = c("T1", "T2"), c("P", "T1"), c("P", "T2")
    out["si_midterm"] = dict(sorted({str(mt): sum(1 for r in rows if r["midterm"] == mt)
                                     for mt in {r["midterm"] for r in rows}}.items(), key=lambda x: str(x[0])))
    out["si_q"] = sorted({r["q"] for r in rows})
    out["si_count"] = len(rows)
    negpat = defaultdict(int)
    for r in rows:
        for (nm, t1, t2, et, p2, q2) in r["cands"]:
            if et == -1:
                negpat[f"mid={r['midterm']}|{nm.split('_')[1]}|{t1}{t2}"] += 1
    out["si_negpat"] = dict(sorted(negpat.items()))
    # L-4: 负像的预像重数（按目标染色身份 key=(PA,PB) 聚合）
    pre = defaultdict(int)
    for r in rows:
        for (nm, t1, t2, et, p2, q2) in r["cands"]:
            if et == -1:
                pre[(p2, q2)] += 1
    tgt = defaultdict(int)
    for (am, bm) in legs:
        PA = partitions_of(n, am, edges)
        PB = partitions_of(n, bm, edges)
        tA, tB = ttype(PA, g, a, b), ttype(PB, g, a, b)
        if eta(tA, tB) == -1:
            tgt[(tuple(sorted((int(v) for v in PA))), tuple(sorted(int(v) for v in PB)))] += 1
    precnt = defaultdict(int)
    for key, v in pre.items():
        precnt[v] += 1
    cover = defaultdict(int)
    for key, v in tgt.items():
        cover[pre.get(key, 0)] += 1
    out["neg_pre_mult"] = {str(k): v for k, v in sorted(precnt.items())}
    out["neg_cover"] = {str(k): v for k, v in sorted(cover.items())}
    out["neg_total"], out["pre_total"] = sum(tgt.values()), sum(pre.values())
    if collect_all:
        out["rows"] = rows
    return out


def main():
    cases = [("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
             ("C4+par", 4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 1)]),
             ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
             ("C5+chord", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]),
             ("K33-e", 6, [(i, 3 + j) for i in range(3) for j in range(3)][:-1])]
    q3 = [(i, j) for i in range(8) for j in range(i + 1, 8) if bin(i ^ j).count("1") == 1]
    cases.append(("Q3", 8, q3))
    res = []
    for tag, n, E in cases:
        rows = []
        for tri in itertools.combinations(range(n), 3):
            rows.append(analyze(n, E, *tri, tag=f"{tag}|{tri}"))
        res.append(dict(tag=tag, n=n, m=len(E), k2=2 * n - len(E), triples=rows))
        for r in rows:
            if r["si_count"]:
                print(f"== {r['tag']} m={r['m']} k2={r['k2']} S={r['S']} delta={r['delta']}")
                print("   rank_bad", r["rank_bad"], "qhist", r["qhist"])
                print("   tc", r["type_count"])
                print("   si", r["si_count"], "mid", r["si_midterm"], "q", r["si_q"], "negpat", r["si_negpat"])
                print("   neg_total", r["neg_total"], "pre_total", r["pre_total"],
                      "pre_mult", r["neg_pre_mult"], "cover", r["neg_cover"])
                break
        # 汇总：全部三元组的 rank_bad 与 delta 范围
        print(f"[{tag}] n={n} m={len(E)} k2={2*n-len(E)} triples={len(rows)} "
              f"rank_bad_sum={sum(r['rank_bad'] for r in rows)} "
              f"delta_vals={sorted({r['delta'] for r in rows})} "
              f"S_vals={sorted({r['S'] for r in rows})} "
              f"si_total={sum(r['si_count'] for r in rows)}")
    with open(RES, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print("saved", RES)


if __name__ == "__main__":
    main()

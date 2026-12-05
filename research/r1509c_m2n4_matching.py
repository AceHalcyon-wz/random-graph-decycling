# -*- coding: utf-8 -*-
"""R1508-C: m = 2n-4 的 (S,I) <-目标类 匹配结构普查。

目标：GAP-60（恒等式 c_SI = c_PT1+c_PT2+c_T1T2 的纸面双射）。
本脚本枚举 S 类与目标类，用「移动 P_ab 上的跨块 B 边」作候选邻域，
跑 Kuhn 匹配，检查 (a) 是否完美 (b) 每个 S 类的可选边数分布 (c) 是否存在规范规则。
"""
from __future__ import annotations

import itertools
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import RDSU, canon_partition, type_of_partition, TYPES  # noqa: E402


def enum_legit(n, edges):
    """返回 [(mask_bitA, partitionA, partitionB)]：mask 为 A 的边下标位集。"""
    m = len(edges)
    dA, dB = RDSU(n), RDSU(n)
    out = []

    def dfs(i, mask):
        if i == m:
            out.append((mask, canon_partition(n, dA), canon_partition(n, dB)))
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


def comps(P):
    d = defaultdict(list)
    for v, b in enumerate(P):
        d[b].append(v)
    return {b: vs for b, vs in d.items()}


def analyse(n, edges, g, a, b, verbose=True):
    legit = enum_legit(n, edges)
    S_class, target, info = [], [], []
    for mask, PA, PB in legit:
        tA = type_of_partition(PA, g, a, b)
        tB = type_of_partition(PB, g, a, b)
        if tA == "S" and tB == "I":
            S_class.append((mask, PA, PB))
        elif (tA, tB) in (("P", "T1"), ("P", "T2"), ("T1", "T2")):
            target.append((mask, PA, PB))
    if verbose:
        print(f"  |S|={len(S_class)}  |target|={len(target)}")
    # 候选邻域：对每个 S 类，沿 B-路径 a->b 的跨 A 块边，翻转
    tgt_set = {}
    for i, (mask, PA, PB) in enumerate(target):
        tgt_set[(mask, PA, PB)] = i
    adj = []
    for mask, PA, PB in S_class:
        cand = []
        # B 的边 = 不在 mask 中的边
        # 求 B 中 a-b 路径
        Badj = defaultdict(list)
        for j, (u, v) in enumerate(edges):
            if not (mask >> j) & 1:
                Badj[u].append((v, j))
                Badj[v].append((u, j))
        # BFS 求路径
        par = {a: None}
        stack = [a]
        while stack:
            x = stack.pop()
            if x == b:
                break
            for y, j in Badj[x]:
                if y not in par:
                    par[y] = (x, j)
                    stack.append(y)
        path = []
        cur = b
        while par[cur] is not None:
            px, j = par[cur]
            path.append(j)
            cur = px
        # 逐边翻转：把该 B 边移入 A
        for j in path:
            u, v = edges[j]
            if PA[u] == PA[v]:
                continue  # 块内边，移入 A 会成环
            nm = mask | (1 << j)
            dA2 = RDSU(n)
            for k, (x, y) in enumerate(edges):
                if (nm >> k) & 1:
                    assert dA2.union(x, y), "非森林"
            PA2 = canon_partition(n, dA2)
            dB2 = RDSU(n)
            okB = True
            for k, (x, y) in enumerate(edges):
                if not (nm >> k) & 1:
                    if not dB2.union(x, y):
                        okB = False
                        break
            if not okB:
                continue
            PB2 = canon_partition(n, dB2)
            key = (nm, PA2, PB2)
            tA2 = type_of_partition(PA2, g, a, b)
            tB2 = type_of_partition(PB2, g, a, b)
            cand.append((j, key, tA2, tB2, key in tgt_set))
        adj.append(cand)
    return S_class, target, adj


def kuhn(nL, adj_idx):
    matchR = {}

    def try_k(u, seen):
        for v in adj_idx[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in matchR or try_k(matchR[v], seen):
                matchR[v] = u
                return True
        return False

    cnt = 0
    for u in range(nL):
        if try_k(u, set()):
            cnt += 1
    return cnt, matchR


def main():
    import networkx as nx
    cases = []
    # 立方图与 2n-4 稀疏图
    Q3 = nx.convert_node_labels_to_integers(nx.hypercube_graph(3))
    cases.append(("Q3", 8, list(Q3.edges())))
    Pet = nx.petersen_graph()
    cases.append(("Petersen", 10, list(Pet.edges())))  # m=15=2n-5
    # C4 双弦
    cases.append(("C4+2chords", 4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)]))
    cases.append(("K4-e", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]))
    # theta 图: 三条长 3 的路
    th = []
    for t in range(3):
        prev = 0
        for i in range(2):
            th.append((prev, 1 + 3 * t + i))
            prev = 1 + 3 * t + i
        th.append((prev, 10))
    cases.append(("theta(3x3)", 11, th))
    # 立方图 n=10, m=15 -> 2n-5；去掉一条边得 m=14
    for name, n, E in cases:
        print(f"\n=== {name} n={n} m={len(E)}  (2n-4={2*n-4})")
        if n > 8:
            print("  skip (n too large for full enum)")
            continue
        for tri in itertools.combinations(range(min(n, 6)), 3):
            Sc, tg, adj = analyse(n, E, *tri, verbose=False)
            idxmap = {i: i for i in range(len(tg))}
            key2i = {}
            for i, t in enumerate(tg):
                key2i[t] = i
            adj_idx = []
            for cand in adj:
                adj_idx.append([key2i[c[1]] for c in cand if c[4]])
            mt, _ = kuhn(len(Sc), adj_idx)
            degs = [len(x) for x in adj_idx]
            good = sum(1 for c in adj for cc in c if cc[4])
            print(f"  tri={tri} |S|={len(Sc):3d} |T|={len(tg):3d} match={mt:3d} "
                  f"cand_degs={sorted(set(degs))} total_cand={good}")


if __name__ == "__main__":
    main()

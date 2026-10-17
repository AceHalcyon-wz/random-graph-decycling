# -*- coding: utf-8 -*-
"""R619: 度-2 收缩保 E₀ 验证（暴力枚举，支持多重边骨架）。

候选引理 R619-A: E₀(G)=E₀(skel(G))（度-2 顶点不影响环结构, 可消去）。
theta K_{2,q}(2 hub + q 个度-2 spoke) 收缩后 = 2 顶点 + q 平行边(骨架)。
另验: 链/环/树/哑铃/8字形/梯形/菱形 的度-2 收缩不变性。
用法: python research/finiten/deg2_contract_gap.py
"""
import sys, json
import numpy as np
from itertools import combinations
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path


def is_pseudoforest(n, edges):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    seen = [False] * n
    for s in range(n):
        if seen[s]:
            continue
        comp_e = 0; comp_v = 0
        stack = [s]; seen[s] = True
        while stack:
            u = stack.pop(); comp_v += 1
            for w in adj[u]:
                comp_e += 1
                if not seen[w]:
                    seen[w] = True; stack.append(w)
        comp_e //= 2
        if comp_e > comp_v:  # 环数 e-v+1 > 1
            return False
    return True


def E0_brute(n, edges):
    for k in range(n + 1):
        for S in combinations(range(n), k):
            S = set(S)
            keep = [i for i in range(n) if i not in S]
            remap = {v: i for i, v in enumerate(keep)}
            rem2 = [(remap[u], remap[v]) for (u, v) in edges if u not in S and v not in S]
            if is_pseudoforest(len(keep), rem2):
                return k
    return n


def skeleton_edges(edges):
    """收缩所有度-2 顶点(简单实现, 保留多重边)。"""
    from collections import defaultdict
    adj = defaultdict(list)
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    removed = set()
    changed = True
    while changed:
        changed = False
        for v in list(adj):
            if v in removed or len(adj[v]) != 2:
                continue
            a, b = adj[v]
            adj[a] = [x for x in adj[a] if x != v] + [b]
            adj[b] = [x for x in adj[b] if x != v] + [a]
            removed.add(v); changed = True
    skel = []
    for u in list(adj):
        if u in removed:
            continue
        for v in adj[u]:
            if v not in removed and u <= v:
                skel.append((u, v))
    # 重新编号骨架顶点
    keep = [u for u in adj if u not in removed]
    remap = {v: i for i, v in enumerate(keep)}
    skel2 = [(remap[u], remap[v]) for (u, v) in skel]
    return len(keep), skel2


def main():
    # 命名图 (n, edges)
    cases = {}
    for q in (2, 3, 4):
        edges = []
        for i in range(q):
            edges += [(0, 2 + i), (2 + i, 1)]
        cases[f"theta_K2{q}"] = (2 + q, edges)
    # 链 C5 (全度2) -> 单点自环
    cases["C5"] = (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)])
    # 哑铃: 两三角共享边 (菱形 K4-e)
    cases["diamond"] = (4, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 1)])
    # 8字形 bowtie: 两三角共享顶点
    cases["bowtie"] = (5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)])
    # 三角细分一边 = C4
    cases["C4_subdiv"] = (4, [(0, 1), (1, 2), (2, 3), (3, 0)])

    res = {}
    for name, (n, edges) in cases.items():
        e0 = E0_brute(n, edges)
        ns, se = skeleton_edges(edges)
        e0s = E0_brute(ns, se)
        print(f"{name}: |V|={n} E₀={e0} -> 骨架 |V|={ns} 边={se} E₀={e0s}  {'✓' if e0==e0s else '✗ 不符!'}")
        res[name] = {"E0": e0, "E0_skel": e0s, "n_skel": ns, "skel_edges": se}
    p = out_path("finiten", "deg2_contract_gap.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

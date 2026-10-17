# -*- coding: utf-8 -*-
"""R632: θ_B 度-2 收缩不变验证 —— theta 图不同路径长度 L 的 θ_B 对比。

若 θ_B(theta K_{2,q}, L) 随 L(内部度-2 顶点数)不变, 则 θ_B 度-2 收缩不变 ⟹ gap 骨架化。
L=1 = 完全二部图 K_{2,q}(R623 已测)。
用法: python research/finiten/theta_L_gap.py
"""
import sys, json
import numpy as np
from itertools import combinations
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.loopy_vectorized import LoopyStructure, loopy_vec


def theta_edges(q, L):
    """2 hub(0,1) + q 条不交路(各 L 内部度-2 顶点)。"""
    edges = []
    for i in range(q):
        path = [0] + [2 + i * L + j for j in range(L)] + [1]
        for a in range(len(path) - 1):
            edges.append((path[a], path[a + 1]))
    return 2 + q * L, edges


def E0_brute(n, edges):
    def is_pf(n, e):
        adj = [[] for _ in range(n)]
        for u, v in e:
            adj[u].append(v); adj[v].append(u)
        seen = [False] * n
        for s in range(n):
            if seen[s]:
                continue
            ce = 0; cv = 0; st = [s]; seen[s] = True
            while st:
                u = st.pop(); cv += 1
                for w in adj[u]:
                    ce += 1
                    if not seen[w]:
                        seen[w] = True; st.append(w)
            if ce // 2 > cv:
                return False
        return True
    for k in range(n + 1):
        for S in combinations(range(n), k):
            S = set(S)
            keep = [i for i in range(n) if i not in S]
            rm = {v: i for i, v in enumerate(keep)}
            e2 = [(rm[u], rm[v]) for (u, v) in edges if u not in S and v not in S]
            if is_pf(len(keep), e2):
                return k
    return n


def theta_B(n, edges, seeds=200):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    struct = LoopyStructure(adj)
    best = np.inf
    for s in range(seeds):
        th, diff, niter, gam, rho = loopy_vec(struct, seed=s, iters=20000, tol=1e-12)
        best = min(best, th)
    return best


def main():
    res = {}
    for q in (2, 3, 4):
        for L in (1, 2, 3, 4):
            n, edges = theta_edges(q, L)
            e0 = E0_brute(n, edges)
            th = theta_B(n, edges)
            print(f"theta q={q} L={L}: E₀={e0} θ_B={th:.4f} gap={e0-th:.4f}")
            res[f"q{q}_L{L}"] = {"E0": e0, "thetaB": th, "gap": e0 - th}
    p = out_path("finiten", "theta_L_gap.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

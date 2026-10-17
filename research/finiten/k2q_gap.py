# -*- coding: utf-8 -*-
"""R623: K_{2,q} 完全二部图的精确 gap 验证 —— L1 角点实例的严格化。

prop:uniformfamily(R297-A): 均匀族 σ_m=(1-(d_v-2)m, m), 能量 θ_B=m(|E|-|V|), m_max=1/(q-1)。
K_{2,q}(2 hub 度 q + q spoke 度 2): |E|=2q, |V|=q+2, m_max=1/(q-1) ⟹ θ_B=(q-2)/(q-1)。
E₀(K_{2,q})=1(删一 hub)。⟹ gap = 1-(q-2)/(q-1) = 1/(q-1), 且 δ=骨架分支顶点数=2。
验证: E₀(暴力) + θ_B(loopy min-sum 多种子) vs 理论 (q-2)/(q-1)。
用法: python research/finiten/k2q_gap.py
"""
import sys, json
import numpy as np
from itertools import combinations
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.loopy_vectorized import LoopyStructure, loopy_vec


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
    for q in (2, 3, 4, 5, 6):
        n = q + 2
        edges = [(0, 2 + i) for i in range(q)] + [(1, 2 + i) for i in range(q)]
        e0 = E0_brute(n, edges)
        th = theta_B(n, edges)
        th_theory = (q - 2) / (q - 1) if q > 1 else 0.0
        gap = e0 - th
        gap_theory = 1.0 / (q - 1) if q > 1 else 0.0
        print(f"K2,{q}: E₀={e0} θ_B={th:.4f} (理论 {(q-2)/(q-1):.4f}) gap={gap:.4f} "
              f"(理论 1/(q-1)={gap_theory:.4f})  δ=2")
        res[f"K2_{q}"] = {"E0": e0, "thetaB": th, "thetaB_theory": th_theory,
                          "gap": gap, "gap_theory": gap_theory}
    p = out_path("finiten", "k2q_gap.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

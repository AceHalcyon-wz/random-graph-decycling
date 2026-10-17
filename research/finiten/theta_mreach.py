# -*- coding: utf-8 -*-
"""R660: theta K_{2,q} 的 θ_B 可达值 m_reach 的 q 依赖 —— 可达性短少的定量规律。

R623: θ_B(K_{2,q}) 可达值 < 族顶 m_max=1/(q-1)。本脚本扫 q=3..10, 测 m_reach,
看是否趋近某个闭式(如 1/q² 或 1/(q-1)²)。
用法: python research/finiten/theta_mreach.py
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.loopy_vectorized import LoopyStructure, loopy_vec


def theta_B(n, edges, seeds=300):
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
    print("q | θ_B | m_reach=θ_B/(q-2) | m_max=1/(q-1) | m_reach/m_max | m_reach·(q-1)²")
    for q in range(3, 11):
        n = q + 2
        edges = [(0, 2 + i) for i in range(q)] + [(1, 2 + i) for i in range(q)]
        th = theta_B(n, edges)
        m_reach = th / (q - 2)
        m_max = 1.0 / (q - 1)
        print(f"{q} | {th:.4f} | {m_reach:.4f} | {m_max:.4f} | "
              f"{m_reach/m_max:.3f} | {m_reach*(q-1)**2:.3f}")
        res[str(q)] = {"thetaB": th, "m_reach": m_reach, "m_max": m_max,
                       "ratio": m_reach / m_max, "m_reach_q1sq": m_reach * (q - 1) ** 2}
    p = out_path("finiten", "theta_mreach.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

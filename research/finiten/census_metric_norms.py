# -*- coding: utf-8 -*-
"""R616: census 算子 T~ 在各种范数/度量下的收缩率 —— 检验凹代价 Wasserstein(Hölder) 是否 <1.
构建 census 矩阵后计算: rho(T~), ||T~||_inf, ||T~||_1, ||T~||_2, ||T~||_Lip(局部), ||T~||_Hölder_p.
用法: python research/finiten/census_metric_norms.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum
from research.finiten.census_j_convention import census_j

def build_census(c, M, N, iters=120):
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c); d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N)*M//N
    edges = np.linspace(0, N, M+1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N-1)]] for b in range(M+1)])
    T = np.zeros((M, M)); cnt = np.zeros(M)
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right')-1, 0, M-1)
        for i in range(N):
            bi = bout[i]; s, e = starts[i], starts[i]+K[i]
            if e > s:
                for kk in range(s, e):
                    T[bi, box_of[flat[kk]]] += J[kk]
            cnt[bi] += 1.0
    T = T / np.maximum(cnt[:, None], 1.0)
    return T, edge_vals

def operator_norms(T, edge_vals):
    rho = max(abs(z) for z in np.linalg.eigvals(T))
    norm_inf = float(np.max(np.abs(T).sum(axis=1)))
    norm_1 = float(np.max(np.abs(T).sum(axis=0)))
    norm_2 = float(np.linalg.norm(T, 2))
    # 局部 Lipschitz (adjacent differences)
    x = edge_vals; dx = np.diff(x); dx = np.maximum(dx, 1e-12)
    D = np.zeros((T.shape[0]-1, T.shape[0]))
    for i in range(T.shape[0]-1):
        D[i, i] = -1.0/dx[i]; D[i, i+1] = 1.0/dx[i]
    # 最小范数右逆 D^+ = D^T (D D^T)^{-1}
    DDt = D @ D.T
    Dp = D.T @ np.linalg.pinv(DDt)
    A = D @ T @ Dp
    norm_lip = float(np.max(np.abs(A).sum(axis=1)))
    # Hölder-p 范数 (p<1, 凹代价): [g]_p = sup |g(x)-g(y)|/|x-y|^p 用相邻差近似
    holder = {}
    for p in (0.3, 0.5, 0.7, 1.0, 1.5, 2.0):
        Dp_ = np.zeros_like(D)
        for i in range(T.shape[0]-1):
            Dp_[i, i] = -1.0/(dx[i]**p); Dp_[i, i+1] = 1.0/(dx[i]**p)
        DDt = Dp_ @ Dp_.T
        Dpp = Dp_.T @ np.linalg.pinv(DDt)
        A_ = Dp_ @ T @ Dpp
        holder[p] = float(np.max(np.abs(A_).sum(axis=1)))
    return dict(rho=rho, norm_inf=norm_inf, norm_1=norm_1, norm_2=norm_2,
                norm_lip=norm_lip, holder=holder)

if __name__ == "__main__":
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    print(f"building census matrix c={c} M={M} N={N} ...")
    T, edge_vals = build_census(c, M, N)
    n = operator_norms(T, edge_vals)
    print(f"c={c}: rho={n['rho']:.4f} ||·||inf={n['norm_inf']:.4f} ||·||1={n['norm_1']:.4f} ||·||2={n['norm_2']:.4f} ||·||Lip={n['norm_lip']:.4f}")
    print("Hölder-p norms:", {p: round(v, 4) for p, v in n['holder'].items()})
    res = {"c": c, "M": M, "N": N, **n}
    p = out_path("finiten", "census_metric_norms.json")
    with open(p, "w") as f: json.dump(res, f, indent=1)
    print("->", p)

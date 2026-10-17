# -*- coding: utf-8 -*-
"""R669: 孤立本征值 0.906 的左本征向量(T~* 本征向量)结构 —— 右向量在负区(R627), 左向量在哪?

左本征向量 l 满足 l·T~ = λ·l, 即 T~^T l = λ l。测其局部化/符号形态, 对照右向量(负区)。
用法: python research/finiten/census_leftvec.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build_T(rng, c, M, N, iters):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    T = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        np.add.at(T, (bout_rep, boxchild), J)
        np.add.at(cnt, bout, 1.0)
    T = T / np.maximum(cnt[:, None], 1.0)
    return T, edge_vals


def main():
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    T, edge_vals = build_T(rng, c, M, N, 120)
    mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
    # 右本征向量
    evr, evecr = np.linalg.eig(T)
    idx = np.argsort(-np.abs(evr))
    gr = np.real(evecr[:, idx[0]])
    # 左本征向量 = T^T 的右本征向量
    evl, evecl = np.linalg.eig(T.T)
    idxl = np.argsort(-np.abs(evl))
    gl = np.real(evecl[:, idxl[0]])
    # 质量集中区域
    def mass_region(g):
        a = np.abs(g)
        o = np.argsort(a)[::-1]
        cum = np.cumsum(a[o]) / a.sum()
        top10 = mid[o[:int(0.1*M)]].mean()
        top10_neg = (mid[o[:int(0.1*M)]] < 0).mean()
        return top10, top10_neg
    r_top, r_neg = mass_region(gr)
    l_top, l_neg = mass_region(gl)
    print(f"右本征向量: 前10%质量 δ={r_top:+.3f} (负区占比 {r_neg:.2f})")
    print(f"左本征向量: 前10%质量 δ={l_top:+.3f} (负区占比 {l_neg:.2f})")
    # 符号
    print(f"右向量符号: 正{float((gr>1e-8).mean()):.2f} 负{float((gr<-1e-8).mean()):.2f}")
    print(f"左向量符号: 正{float((gl>1e-8).mean()):.2f} 负{float((gl<-1e-8).mean()):.2f}")
    p = out_path("finiten", "census_leftvec.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"r_top": float(r_top), "r_neg": float(r_neg),
                   "l_top": float(l_top), "l_neg": float(l_neg)}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

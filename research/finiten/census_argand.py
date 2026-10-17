# -*- coding: utf-8 -*-
"""R666: T~ 完整本征值复平面分布 + 数值范围 —— 非正常性的几何结构。

R625: σ(T~)=[0,sup p_A] 密集 + 孤立点 0.906。本脚本测完整谱的复平面分布,
看孤立点 vs 密集谱的几何分离, 以及数值范围(非正常性的度量)。
用法: python research/finiten/census_argand.py [c] [M] [N]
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
    return T


def main():
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    T = build_T(rng, c, M, N, 120)
    ev = np.linalg.eigvals(T)
    # 复平面分布
    re = ev.real; im = ev.imag
    print(f"=== 本征值复平面分布 ===")
    print(f"  实部范围 [{re.min():.3f}, {re.max():.3f}], 虚部范围 [{im.min():.3f}, {im.max():.3f}]")
    print(f"  |Im|>0.01 的本征值数 = {(np.abs(im)>0.01).sum()} (复数本征值)")
    # 模分布
    mag = np.abs(ev)
    print(f"  模分布: <0.5:{(mag<0.5).sum()}  [0.5,0.88):{((mag>=0.5)&(mag<0.88)).sum()}  [0.88,0.95):{((mag>=0.88)&(mag<0.95)).sum()}  >=0.95:{(mag>=0.95).sum()}")
    # 数值范围(近似: 随机 Rayleigh 商)
    nr = []
    for _ in range(200):
        g = rng.normal(0, 1, M); g = g / np.linalg.norm(g)
        nr.append(complex(np.dot(g, T @ g)))
    nr = np.array(nr)
    print(f"=== 数值范围(近似) ===")
    print(f"  Re 范围 [{nr.real.min():.3f}, {nr.real.max():.3f}], |z| max={np.abs(nr).max():.3f}")
    print(f"  数值半径 w(T~)≈{np.abs(nr).max():.3f} (>1 ⟹ 非正常)")
    p = out_path("finiten", "census_argand.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"re_range": [float(re.min()), float(re.max())],
                   "im_range": [float(im.min()), float(im.max())],
                   "n_complex": int((np.abs(im) > 0.01).sum()),
                   "w_approx": float(np.abs(nr).max())}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

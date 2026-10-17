# -*- coding: utf-8 -*-
"""R617c: TA/TBabs 的 Perron 根结构（帽原子吸收检验）+ M 标度。

R617b 发现 ρ(TA-t·TBabs) 在 t=-0.5 处≈1。疑点: TA 是 sub-stochastic，帽原子 δ=1/2
可能吸收自环(真实 ρ(TA)=1)，M=300 离散化把它稀释成 0.89。本脚本检验:
  1. TA/TBabs 的最大实本征值(Perron 根) + 本征向量是否集中在帽(δ≈1/2)。
  2. ρ 随 M 的标度(M=200/300/600): 若 ρ(TA)→1 则是帽伪影; 若稳定 <1 则真亚临界。
用法: python research/finiten/census_perron.py [c] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build_blocks(rng, c, M, N, iters):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c); d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    TA = np.zeros((M, M)); TBneg = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        pos = J > 0; neg = J < 0
        np.add.at(TA, (bout_rep[pos], boxchild[pos]), J[pos])
        np.add.at(TBneg, (bout_rep[neg], boxchild[neg]), J[neg])
        np.add.at(cnt, bout, 1.0)
    TA = TA / np.maximum(cnt[:, None], 1.0)
    TBneg = TBneg / np.maximum(cnt[:, None], 1.0)
    return TA, -TBneg, edge_vals


def perron(A):
    ev, evec = np.linalg.eig(A)
    # Perron 根 = 最大实本征值
    k = int(np.argmax(np.real(ev)))
    return complex(ev[k]).real, np.real(evec[:, k]), ev


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    N = int(sys.argv[2]) if len(sys.argv) > 2 else (1 << 16)
    res = {}
    for M in (200, 300, 600):
        rng = np.random.default_rng(0)
        TA, TBabs, edge_vals = build_blocks(rng, c, M, N, 120)
        mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
        rA, vA, evA = perron(TA)
        rB, vB, evB = perron(TBabs)
        rhoA = max(abs(z) for z in evA)
        rhoB = max(abs(z) for z in evB)
        # 本征向量集中在帽(δ≈1/2)?
        vA = np.abs(vA); vA = vA / (vA.sum() + 1e-300)
        vB = np.abs(vB); vB = vB / (vB.sum() + 1e-300)
        cap_mass_A = float(vA[mid > 0.48].sum())
        cap_mass_B = float(vB[mid > 0.48].sum())
        print(f"M={M}: Perron(TA)={rA:+.4f} rho(TA)={rhoA:.4f} | Perron(TBabs)={rB:+.4f} rho(TBabs)={rhoB:.4f} | vA 帽质量={cap_mass_A:.3f} vB 帽质量={cap_mass_B:.3f}")
        res[str(M)] = {"perron_TA": rA, "rho_TA": rhoA, "perron_TB": rB, "rho_TB": rhoB,
                       "cap_mass_vA": cap_mass_A, "cap_mass_vB": cap_mass_B}
    p = out_path("finiten", "census_perron.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

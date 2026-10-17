# -*- coding: utf-8 -*-
"""R776：低 c 段的**精确** census 谱——两原子理想化模型（0 原子 + 帽原子类）的闭式矩阵

动机：R775 发现 c ≤ 2.5 段（R257 记录为"0 原子 + 帽原子(0.5)"）使秩箱/软窗口径退化
（箱值间距 → 0，带宽失义），成为**口径盲区**。本脚本对该理想化模型做**精确枚举**，
给出 ρ(p; c) 的闭式（p = 帽原子类质量），从而把低 c 段从"口径盲区"变为"可精确计算"。

模型（两原子）：μ = (1−p)δ_z + p δ_c，z = 0（含 ≤0 全部并入），c = 0.5。
  形状递归 δ' = D − (S−1)⁺，D = max 输入的 ⁺，S = Σ 输入的 ⁺；K ~ Poisson(c)。
  对 k 个输入、其中 m 个帽：D = 0.5·1[m≥1]，S = 0.5m，δ' = 0.5·1[m≥1] − (0.5m−1)⁺
    ⟹ m ∈ {1,2}: δ' = 0.5（帽类）；m = 0 或 m ≥ 3: δ' ≤ 0（z 类）。
  C1 线性化（tie 取首 argmax）：J_k = 1[k=argmax] − 1[S>1]，S>1 ⟺ m ≥ 3。
    Σ_{帽槽} J = 1 − m·1[m≥3]；Σ_{z槽} J = −(k−m)·1[m≥3]。
  矩阵（条件期望口径，同 census_spectrum）：T[i,j] = E[Σ_k J_k 1[δ_k∈类j] | δ'∈类i]。

用法：python research/finiten/census_twoatom_exact.py [cs] [p网格]
落盘：decycling_results/finiten/census_twoatom_exact.json
"""
import sys, os, json, math
import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path


def rho_two_atom(c, p, Kmax=60):
    """精确 2×2 矩阵 T（行=输出类 {帽, z}，列=输入类 {帽, z}），返回 (rho, T)"""
    T = np.zeros((2, 2)); Pout = np.zeros(2)
    for k in range(Kmax + 1):
        pk = math.exp(-c) * c ** k / math.factorial(k)
        if pk < 1e-300:
            continue
        for m in range(k + 1):
            prob = pk * math.comb(k, m) * (p ** m) * ((1 - p) ** (k - m))
            if prob == 0.0:
                continue
            # 输出类
            if m == 1 or m == 2:
                i = 0            # 帽类
            else:
                i = 1            # z 类
            sh = 1.0 if m >= 3 else 0.0
            w_cap = 1.0 - m * sh          # 帽槽的 ΣJ
            w_z = -(k - m) * sh           # z 槽的 ΣJ
            T[i, 0] += prob * w_cap
            T[i, 1] += prob * w_z
            Pout[i] += prob
    T = T / np.maximum(Pout[:, None], 1e-300)
    ev = np.linalg.eigvals(T)
    return float(max(abs(z) for z in ev)), T


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['1.5', '2', '2.5'])]
    ps = [float(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else
                             ['0.1', '0.2', '0.3', '0.4', '0.5', '0.6', '0.7', '0.8', '0.9', '1.0'])]
    out = []
    for c in cs:
        for p in ps:
            rho, T = rho_two_atom(c, p)
            out.append(dict(c=c, p=p, rho=round(rho, 5),
                            T=[[round(float(x), 5) for x in row] for row in T]))
            print('c=%.2f p=%.2f  rho=%.5f  T=%s' % (c, p, rho, np.round(T, 4).tolist()), flush=True)
    p_out = out_path('finiten', 'census_twoatom_exact.json')
    with open(p_out, 'w') as f:
        json.dump(out, f, indent=1)
    print('saved', p_out)


if __name__ == '__main__':
    main()

# -*- coding: utf-8 -*-
"""census 算子谱：J 约定审计（C0/C1/C2）+ 忠实口径幂迭代（R276/R277 修正版）。

零温形状递归 δ' = M − (S−1)⁺（M=max(δ_k)⁺, S=Σ(δ_k)⁺）只经输入正部依赖输入，
真（双侧导数）线性化 J_k = ∂δ'/∂δ_k 对严格负输入为 0 ⟹ 数学正确 census 口径 C1:
   J_k = w_k − 1[S>1] 施加于 δ_k>0 槽位; δ_k=0 仅当 D=0（全 ≤0）时按 argmax 权重 w_k;
   δ_k<0 一律 J=0。
C0（tilde_census_probe 旧 census_step 的 J=w−shift 对全部槽位生效）= 无裁剪递归
ψ(δ)=D−(Σδ_k−1)⁺ 的伪线性化。

【R276/R277 重大修正】旧实现（逐粒子投影 + h[flat] 读）把场在子代处去相关（dnew⊥d），
迭代算子退化为秩一、谱半径 = |E[ΣJ]|（伪象：C1 0.40 / C0 0.60）。本脚本已改**忠实口径**：
场 g 是固定 μ-分位箱表，子代按 `g[box_of[flat]]`（冻结真值箱）读取，父输出按
searchsorted(edge_vals, dnew) 入同一组箱。

忠实权威值（N=2¹⁷、M=1500、3 种子, decycling_results/finiten/census_faithful_cert.json）:
   C1: ρ(3)≈0.93–0.95、ρ(3.5)≈0.95–0.97、ρ(4)≈0.98（全程亚临界、最小近 c=3）
   C0: ρ(3)≈0.956、ρ(3.5)≈1.39、ρ(4)≈1.81（穿越 c≈3.1–3.2）
报告 census/重构谱必须注明 J 约定（附录 D-36）与读取口径（附录 D-37）。

用法: python research/finiten/census_j_convention.py [c...]
"""
import sys
import json

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out as out_path                      # noqa: E402
from research.finiten.delta_popdyn_lyapunov import (            # noqa: E402
    draw_inputs, delta_step, seg_max, seg_sum)


def census_j(d, flat, starts, K, N, conv):
    """每槽位 J 权重。conv ∈ {'C0','C1','C2'}."""
    dp = np.maximum(d[flat], 0.0)
    D = seg_max(dp, K, starts, N)
    S = seg_sum(dp, K, starts, N)
    is_max = dp >= np.repeat(D, K)
    is_max &= np.repeat(K > 0, K)
    cnt = seg_sum(is_max.astype(float), K, starts, N)
    w = is_max.astype(float) / np.maximum(np.repeat(cnt, K), 1.0)
    J = w - np.repeat((S > 1.0).astype(float), K)
    if conv == 'C0':
        return J
    dv = d[flat]
    J1 = np.where(dv > 0, J, 0.0)
    if conv == 'C1':
        # δ=0 仅当 D=0（全输入≤0）时为 argmax（w>0、shift=0 ⟹ J=w）
        J1 = np.where((dv == 0) & (np.repeat(D, K) == 0), w, J1)
    return J1


def census_rho(c, conv, N=1 << 17, M=1200, iters=350, burn=250, seed=0):
    """忠实口径 census 谱：场为固定 μ-分位箱表，子代按冻结真值箱读取。返回 (e^λ, λ)。"""
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    g = rng.normal(0.0, 1.0, M)
    g = g / np.linalg.norm(g)
    factors = []
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, conv)
        gchild = g[box_of[flat]]                          # 子代真值箱（忠实，D-37）
        sumJ = np.where(K == 0, 0.0, seg_sum(gchild * J, K, starts, N))
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        acc = np.zeros(M)
        cnt = np.zeros(M)
        np.add.at(acc, bout, sumJ)
        np.add.at(cnt, bout, 1.0)
        g = acc / np.maximum(cnt, 1.0)
        nrm = np.linalg.norm(g)
        if nrm > 0:
            g = g / nrm
            factors.append(nrm)
    lam = float(np.mean(np.log(factors[-100:])))
    return float(np.exp(lam)), lam


def main():
    cs = [float(x) for x in sys.argv[1:]] or [3.0]
    res = {}
    for c in cs:
        res[str(c)] = {}
        for conv in ('C1', 'C0', 'C2'):
            e, lam = census_rho(c, conv, seed=11)
            res[str(c)][conv] = {'e_lambda': e, 'lambda': lam}
            print(f'c={c} {conv}: rho={e:.4f}')
    p = out_path("finiten", "census_j_convention.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print('->', p)


if __name__ == '__main__':
    main()

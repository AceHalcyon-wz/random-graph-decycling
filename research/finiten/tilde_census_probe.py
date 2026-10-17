"""R228: census 算子 T̃ 谱分解探针（R227 的独立重建 + 主特征向量结构提取）.

δ-规范（R222）零温形状映射: δ' = M − (S−1)⁺, M=max δ_k⁺, S=Σδ_k⁺。
R226/R227: RDE 稳定性的正确对象 = 条件期望 census 算子 T̃（δ-可测场空间），
前向随机积被运动学噪声污染已作废。本脚本独立重建 T̃:

  1. 平稳形状分布 μ_δ（冻结种群，popdyn 烧入）;
  2. 分位箱 δ-可测投影 + 幂迭代 ⟹ ρ(T̃; c) 与主特征向量 g₁(δ);
  3. g₁ 结构诊断（帽原子 0.5 / 负尾 / 符号结构）⟹ 指导解析谱界路线;
  4. "孤立正帽谱系存活核"（S≤1 且 argmax 槽位）vs 全算子的贡献分解。

落盘: decycling_results/finiten/tilde_census_probe.json
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.delta_popdyn_lyapunov import (  # noqa: E402
    draw_inputs, seg_max, seg_sum, delta_step, popdyn_delta)


def census_step(h, d, flat, starts, K, N, tie):
    """一步 census: h'(父) = Σ_slots J_slot·h(子)，J = argmax − shift。
    返回 h'（父输出 δ' 由 delta_step 给出，调用方负责 δ-可测投影）。"""
    dp = np.maximum(d[flat], 0.0)
    D = seg_max(dp, K, starts, N)
    S = seg_sum(dp, K, starts, N)
    is_max = dp >= np.repeat(D, K)
    is_max &= np.repeat(K > 0, K)
    if tie == "first":
        cs = np.cumsum(is_max, dtype=np.int64)
        nz = np.flatnonzero(K)
        base_seg = cs[starts[nz]] - is_max[starts[nz]]
        base = np.repeat(base_seg, K[nz])
        within = cs - base
        w = (is_max & (within == 1)).astype(np.float64)
    else:
        cnt = seg_sum(is_max.astype(np.float64), K, starts, N)
        w = is_max.astype(np.float64) / np.maximum(np.repeat(cnt, K), 1.0)
    shift = (S > 1.0).astype(np.float64)
    J = w - np.repeat(shift, K)
    hp = np.where(K == 0, 0.0, seg_sum(h[flat] * J, K, starts, N))
    # 附加诊断: 分离 S≤1（纯 argmax 谱系）与 S>1（shift 项）的贡献
    hp_arg = np.where(K == 0, 0.0, seg_sum(h[flat] * w, K, starts, N))
    hp_sh = np.where(K == 0, 0.0, seg_sum(h[flat] * np.repeat(shift, K),
                                          K, starts, N))
    return hp, hp_arg, hp_sh


def project_box(h, d, M):
    """δ-可测投影（向量化）: 按 δ 排序的分位箱（每箱等粒子）取平均回填。"""
    N = len(d)
    order = np.argsort(d, kind="stable")
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    srt = h[order]
    sums = np.add.reduceat(srt, edges[:-1])
    cnts = np.diff(edges)
    means = sums / np.maximum(cnts, 1)
    return means[box_of]


def power_iter(c, N=1 << 17, M=1500, iters=400, tie="sym", seed=0,
               burn=250, record_every=25):
    rng = np.random.default_rng(seed)
    # 平稳形状分布（冻结）
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind="stable")
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    # 随机 δ-可测初始场（分位箱独立高斯）
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    h = rng.normal(0.0, 1.0, M)[box_of]
    factors = []
    logs = []
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        hp, hp_arg, hp_sh = census_step(h, d, flat, starts, K, N, tie)
        # δ-可测投影: 新 δ' 分位箱均值
        dp_new = delta_step(d, flat, starts, K, N)
        h_new = project_box(hp, dp_new, M)
        # 注意: 不去均值 — 常数方向是 δ-可测主谱的合法分量,
        # 去均值会把谱半径人为压低（R228 诊断; 教训入附录 D）
        nrm = np.linalg.norm(h_new)
        if nrm > 0:
            h = h_new / nrm
            factors.append(nrm)
        if (t + 1) % record_every == 0:
            seg = np.array(factors[-record_every:])
            logs.append((t + 1, float(np.mean(np.log(seg)))))
    lam = float(np.mean(np.log(factors[-100:]))) if len(factors) > 100 \
        else float(np.mean(np.log(factors)))
    # 主特征向量 g₁: 当前 h 的分位箱均值（δ-可测表示）
    g1 = np.zeros(M)
    dcent = np.zeros(M)
    for b in range(M):
        sel = order[edges[b]:edges[b + 1]]
        g1[b] = h[sel].mean()
        dcent[b] = d[sel].mean()
    return {"lambda": lam, "e_lambda": float(np.exp(lam)),
            "g1_box": g1.tolist(), "d_box": dcent.tolist(),
            "convergence": logs}, d


def structure_stats(d, c):
    """平稳 μ_δ 的结构统计: 帽原子 0.5 / 零原子 / 负尾 / 正质量。"""
    return {
        "atom_0p5": float(np.mean(np.abs(d - 0.5) < 1e-9)),
        "atom_0": float(np.mean(np.abs(d) < 1e-9)),
        "frac_pos": float(np.mean(d > 1e-9)),
        "frac_neg": float(np.mean(d < -1e-9)),
        "mean": float(np.mean(d)), "q01": float(np.quantile(d, 0.01)),
        "q99": float(np.quantile(d, 0.99)),
        "min": float(np.min(d)), "max": float(np.max(d)),
    }


def main():
    res = {}
    for c in (2.0, 3.0, 3.25, 3.5, 4.0):
        out = {}
        for tie in ("sym", "first"):
            r, d = power_iter(c, N=1 << 17, M=1200, iters=350, tie=tie)
            out[tie] = r["lambda"]
        _, d = popdyn_delta(c, N=1 << 18, seed=1)
        res[str(c)] = {"lambda_sym": out["sym"],
                       "lambda_first": out["first"],
                       "e_lambda_sym": float(np.exp(out["sym"])),
                       "structure": structure_stats(d, c)}
        print(f"c={c}: λ̃_sym={out['sym']:+.4f} (e={np.exp(out['sym']):.3f}) "
              f"| atom0.5={res[str(c)]['structure']['atom_0p5']:.3f} "
              f"frac_pos={res[str(c)]['structure']['frac_pos']:.3f} "
              f"min={res[str(c)]['structure']['min']:.2f}")
    # 主特征向量结构（c=3, sym）详细提取
    r3, d3 = power_iter(c=3.0, N=1 << 17, M=1500, iters=350, tie="sym")
    res["c3_g1"] = {"d_box": r3["d_box"][::10], "g1_box": r3["g1_box"][::10]}
    res["notes"] = [
        "λ̃ = census 算子 T̃ 谱半径的对数（每步收缩因子 e^{λ̃}）",
        "δ-帽引理: δ_k≤0.5 ∀k ⟹ δ'≤0.5（S≤1: M≤0.5; S>1: R=S−M>0.5 ⟹ δ'=1−R）",
        "0.5 原子自持: 恰一正输入=0.5 且其余≤0 ⟹ δ'=0.5",
        "λ̃<1 ⟺ 零温 RS 形状动力学 census 稳定（E′ localconv 的零温判据）",
    ]
    p = Path(out_path("finiten", "tilde_census_probe.json"))
    p.write_text(json.dumps(res, indent=1, default=float))
    print("written:", p)


if __name__ == "__main__":
    main()

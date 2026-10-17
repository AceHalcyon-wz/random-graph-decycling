"""R222: 零温 δ-规范种群动力学 + 线性化 Lyapunov 指数 λ(∞)（局部稳定程序）.

R221 裁决后，min-sum 消息模平移规范由单标量 δ = B − C 决定（(B,C) 绝对规范
树 DP 已钉死）。零温形状递归（1 维，K~Poisson(c) 输入）:
    δ' = D − (S − 1)⁺,   D = max_k(δ_k)⁺,   S = Σ_k δ_k⁺
其中 ⁺ = max(·,0)。Jacobian（远离 tie/S=1 处）: ∂δ'/∂δ_k = 1[k=argmax] − 1[S>1]，
二值 ⟹ 线化算子 = "argmax 谱系马尔可夫核 + 秩一平移耦合"，是局部稳定谱半径
解析界的正确载体。A = min(B,C) 的水平动力学 A' = ΣA_k + min(1, S−D) 发散
（物理：子树代价随深度线性增长），故平稳对象 = 形状分布 μ_δ。

本脚本:
  1. δ-种群动力学定态 μ_δ（c=1.5/2/3/4），落盘直方图;
  2. 扰动追踪（R146 方法，1-D 二值 Jacobian 版）⟹ 渐近谱半径 λ(∞, c);
  3. 对照有限 β 谱半径 λ(β)（R146: c=3 递增、β_l≈20）——零温极限落在哪侧。
落盘: decycling_results/finiten/delta_popdyn_lyapunov.json
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from decycling.paths import out as out_path  # noqa: E402


def draw_inputs(rng, N, c, Kmax=40):
    """每粒子 Poisson(c) 个输入（截断 Kmax），返回 (flat, starts, K)。"""
    K = rng.poisson(c, N)
    K = np.minimum(K, Kmax)
    T = int(K.sum())
    starts = np.zeros(N, dtype=np.int64)
    np.cumsum(K[:-1], out=starts[1:])
    flat = rng.integers(0, N, T)
    return flat, starts, K


def seg_max(vals, K, starts, N):
    out = np.full(N, -np.inf)
    nz = np.flatnonzero(K)
    if nz.size:
        out[nz] = np.maximum.reduceat(vals, starts[nz])
    return out


def seg_sum(vals, K, starts, N):
    out = np.zeros(N)
    nz = np.flatnonzero(K)
    if nz.size:
        out[nz] = np.add.reduceat(vals, starts[nz])
    return out


def delta_step(d, flat, starts, K, N):
    """δ' = D − (S−1)⁺，输入 δ 经 ⁺ 后取。K=0（叶）时 δ'=0。"""
    dp = np.maximum(d[flat], 0.0)
    D = seg_max(dp, K, starts, N)
    S = seg_sum(dp, K, starts, N)
    out = D - np.maximum(S - 1.0, 0.0)
    out = np.where(K == 0, 0.0, out)
    return out


def popdyn_delta(c, N=1 << 19, iters=600, seed=0, burn=200):
    """δ-种群动力学定态。返回 (样本数组, 收敛诊断)。"""
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 1.0, N)
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
        if t == burn:
            snap = d.copy()
    return d, snap


def lyapunov_delta(c, N=1 << 19, iters=400, seed=0, n_probe=64):
    """扰动追踪：定态种群上叠加 n_probe 个正交扰动方向的渐近增长率.

    返回 (各方向 Lyapunov 指数列表, 定态 δ 样本)。做法: 主种群 P 演化定态;
    探针种群 Q^{(a)} = P + ε·h^{(a)}（每个方向一组），每步与主种群同输入演化:
        δ_Q' = f(δ_Q inputs),  h' = Σ_k J_k·h_input   (J 二值, tie 用首 argmax)
    增长率 = (1/步数)·ln(‖h‖/‖h₀‖) 中位数稳定值。
    """
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 1.0, N)
    # 主种群烧入
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    # 探针初始化：正交随机符号向量
    H = rng.choice([-1.0, 1.0], size=(n_probe, N)) / np.sqrt(N)
    H = H - H.mean(axis=1, keepdims=True)
    norms0 = np.linalg.norm(H, axis=1)
    logs = np.zeros(n_probe)
    Ttrack = 200
    for t in range(Ttrack):
        flat, starts, K = draw_inputs(rng, N, c)
        d_new = delta_step(d, flat, starts, K, N)
        # Jacobian 元素（主种群输入上）
        dp = np.maximum(d[flat], 0.0)
        D = seg_max(dp, K, starts, N)
        S = seg_sum(dp, K, starts, N)
        # argmax 槽位：每段的第一个最大值位置
        argmax_slot = np.full(N, -1, dtype=np.int64)
        nz = np.flatnonzero(K)
        if nz.size:
            st, en = starts[nz], starts[nz] + K[nz]
            for a, (s0, e0) in enumerate(zip(st, en)):
                seg = dp[s0:e0]
                argmax_slot[nz[a]] = s0 + int(np.argmax(seg))
        is_argmax = np.zeros(len(flat), dtype=np.float64)
        ok = argmax_slot >= 0
        is_argmax[argmax_slot[ok]] = 1.0
        shift_term = (S > 1.0).astype(np.float64)   # 每输出一个标量
        # h'_{i} = Σ_k [1[k=argmax] − 1[S>1]]·h_input(k)
        for a in range(n_probe):
            h = H[a]
            gathered = h[flat] * (is_argmax - np.repeat(shift_term, K))
            hp = seg_sum(gathered, K, starts, N)
            hp = np.where(K == 0, 0.0, hp)
            H[a] = hp
        d = d_new
        if t % 20 == 19:
            nrm = np.linalg.norm(H, axis=1)
            logs += np.log(np.maximum(nrm, 1e-300))
            H = H / nrm[:, None]
    lyap = logs / Ttrack
    return lyap, d


def main():
    res = {"popdyn": {}, "lyapunov": {}}
    for c in (1.5, 2.0, 3.0, 4.0):
        d, snap = popdyn_delta(c, N=1 << 18, seed=1)
        res["popdyn"][str(c)] = {
            "mean": float(np.mean(d)), "std": float(np.std(d)),
            "q05": float(np.quantile(d, 0.05)),
            "q50": float(np.quantile(d, 0.5)),
            "q95": float(np.quantile(d, 0.95)),
            "min": float(np.min(d)), "max": float(np.max(d)),
            "frac_neg": float(np.mean(d < 0)),
        }
        lyap, _ = lyapunov_delta(c, N=1 << 17, seed=2, n_probe=48)
        srt = np.sort(lyap)[::-1]
        res["lyapunov"][str(c)] = {
            "lambda_top": float(srt[0]), "lambda_2": float(srt[1]),
            "lambda_median": float(np.median(lyap)),
            "lambda_min": float(srt[-1]),
        }
        print(f"c={c}: μ_δ mean={res['popdyn'][str(c)]['mean']:+.4f} "
              f"std={res['popdyn'][str(c)]['std']:.4f} "
              f"frac_neg={res['popdyn'][str(c)]['frac_neg']:.3f} | "
              f"λ_top={srt[0]:+.4f} λ_2={srt[1]:+.4f}")

    res["notes"] = [
        "δ=B−C 为 min-sum 消息模平移规范的形状标量（R220/R221 树 DP 钉死）",
        "零温形状递归 δ'=D−(S−1)⁺，D=max(δ_k)⁺、S=Σδ_k⁺，K~Poisson(c)",
        "λ_top < 1 ⟺ 零温 RS 形状动力学局部稳定（E′ localconv 的零温版判据）",
        "A=min(B,C) 水平发散（子树代价随深度增长），平稳对象=形状分布",
    ]
    p = Path(out_path("finiten", "delta_popdyn_lyapunov.json"))
    p.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res["lyapunov"], indent=1))


if __name__ == "__main__":
    main()

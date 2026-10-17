"""R223: λ(∞,c) 大 c 扫描 + tie 稳健性（向量化版）.

零温 δ-形状动力学（R222）: δ' = D − (S−1)⁺, D=max(δ_k)⁺, S=Σδ_k⁺。
Jacobian: ∂δ'/∂δ_k = w_arg[k] − 1[S>1]，w_arg 为段内 argmax 权重
（tie=first 取首个最大；tie=sym 并列均分——两个子梯度极端）。
本脚本向量化 w_arg（掩码 + 段内计数），扫描 c ∈ {3,4,4.5,5,6,8,10}
定位零温重构阈值 λ(∞,c)=1，并检验 tie 约定稳健性。
落盘: decycling_results/finiten/delta_lyapunov_scan.json
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.delta_popdyn_lyapunov import (  # noqa: E402
    draw_inputs, seg_max, seg_sum, delta_step, popdyn_delta)


def argmax_weights(dp, K, starts, N, tie):
    """段内 argmax 权重（向量化）。返回 (w, shift_flag)：w 为 len(dp) 权重。"""
    D = seg_max(dp, K, starts, N)
    S = seg_sum(dp, K, starts, N)
    is_max = dp >= np.repeat(D, K)          # 段内最大（含并列）
    is_max &= np.repeat(K > 0, K)
    if tie == "first":
        # 段内首个最大：段内 cumsum(is_max)==1 的位置
        cs = np.cumsum(is_max, dtype=np.int64)
        nz = np.flatnonzero(K)
        base_seg = cs[starts[nz]] - is_max[starts[nz]]     # 每段偏移
        base = np.repeat(base_seg, K[nz])                  # 展平到槽位
        within = cs - base
        w = (is_max & (within == 1)).astype(np.float64)
    else:
        cnt = seg_sum(is_max.astype(np.float64), K, starts, N)
        w = is_max.astype(np.float64) / np.maximum(np.repeat(cnt, K), 1.0)
    return w, (S > 1.0), D, S


def lyap_delta(c, N=1 << 17, seed=2, n_probe=48, tie="first", Ttrack=200,
               burn=300):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    H = rng.choice([-1.0, 1.0], size=(n_probe, N)) / np.sqrt(N)
    H = H - H.mean(axis=1, keepdims=True)
    logs = np.zeros(n_probe)
    for t in range(Ttrack):
        flat, starts, K = draw_inputs(rng, N, c)
        d_new = delta_step(d, flat, starts, K, N)
        dp = np.maximum(d[flat], 0.0)
        w, shift, D, S = argmax_weights(dp, K, starts, N, tie)
        base = w - np.repeat(shift.astype(np.float64), K)
        Hn = np.empty_like(H)
        for a in range(n_probe):
            Hn[a] = np.where(K == 0, 0.0,
                             seg_sum(H[a, flat] * base, K, starts, N))
        H = Hn
        d = d_new
        if t % 20 == 19:
            nrm = np.linalg.norm(H, axis=1)
            logs += np.log(np.maximum(nrm, 1e-300))
            H = H / nrm[:, None]
    ly = np.sort(logs / Ttrack)[::-1]
    return ly


def main():
    res = {}
    print("c     λ_top(first) λ_top(sym)  λ_2(sym)   atom@0   mean_δ")
    for c in (3.0, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0):
        d, _ = popdyn_delta(c, N=1 << 17, seed=1)
        at0 = float(np.mean(np.abs(d) < 1e-12))
        lf = lyap_delta(c, seed=2, tie="first")
        lsy = lyap_delta(c, seed=3, tie="sym")
        res[str(c)] = {
            "lambda_first": float(lf[0]), "lambda_sym": float(lsy[0]),
            "lambda2_sym": float(lsy[1]), "atom0": at0,
            "mean_delta": float(np.mean(d)),
        }
        print(f"{c:4.1f}  {lf[0]:+.4f}      {lsy[0]:+.4f}     "
              f"{lsy[1]:+.4f}    {at0:.4f}   {np.mean(d):+.3f}")
    p = Path(out_path("finiten", "delta_lyapunov_scan.json"))
    p.write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()

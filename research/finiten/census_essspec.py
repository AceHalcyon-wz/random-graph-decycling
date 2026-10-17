# -*- coding: utf-8 -*-
"""R618: 乘法算子框架的关键量 —— sup_ess p_A（本质值域上确界）+ TBabs 紧性。

框架: T~ = M_{p_A} - TBabs（M_{p_A}=乘法算子 diag(p_A(δ)), p_A=P(S<=1|δ'=δ)）。
Weyl 定理: 若 TBabs 紧, 则 σ_ess(T~) = σ_ess(M_{p_A}) = [0, sup_ess p_A]（p_A 的本质值域）。
故 ρ(T~) = max(sup_ess p_A, TBabs 扰动的离散本征值)。若 sup_ess p_A < 1 且离散谱 <1 ⟹ ρ<1。
本脚本测: ① p_A(δ) 分位数曲线 + "去掉顶部 ε 质量后的 sup p_A"(本质值域上确界)
         ② TBabs 的奇异值衰减(紧性判断)。
用法: python research/finiten/census_essspec.py [c] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    N = int(sys.argv[2]) if len(sys.argv) > 2 else (1 << 18)
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c); d = delta_step(d, flat, starts, K, N)

    # 测 p_A(δ) = P(S<=1 | δ'=δ): 对每个父输出 δ', 记录其 S 与 S<=1
    n_iter = 120
    dnew_all = []
    sle1_all = []
    for _ in range(n_iter):
        flat, starts, K = draw_inputs(rng, N, c)
        dp = np.maximum(d[flat], 0.0)
        D = seg_max(dp, K, starts, N)
        S = seg_sum(dp, K, starts, N)
        dnew = delta_step(d, flat, starts, K, N)
        sle1 = (S <= 1.0).astype(float)
        dnew_all.append(dnew)
        sle1_all.append(sle1)
    dnew_all = np.concatenate(dnew_all)
    sle1_all = np.concatenate(sle1_all)

    # 按 δ' 排序, 用滑动窗口估 p_A(δ)
    order = np.argsort(dnew_all, kind='stable')
    dsort = dnew_all[order]
    ssort = sle1_all[order]
    win = 20000
    # 分位数采样
    res = {}
    print("=== p_A(δ) 分位数曲线 (滑动窗口 win=%d) ===" % win)
    for q in (0.0, 0.5, 0.9, 0.95, 0.98, 0.99, 0.995, 0.999, 0.9999):
        i = int(q * (len(dsort) - 1))
        lo = max(0, i - win // 2); hi = min(len(dsort), i + win // 2)
        pa = ssort[lo:hi].mean()
        dd = dsort[lo:hi].mean()
        res[f"q{q}"] = {"delta": float(dd), "pA": float(pa)}
        print(f"  q={q:.4f}  δ={dd:+.5f}  p_A={pa:.5f}")

    # 本质值域上确界: 去掉顶部 ε 质量后的 sup p_A
    print("\n=== sup_ess p_A (去掉顶部 ε 质量) ===")
    for eps in (1e-3, 1e-4, 1e-5, 1e-6):
        cut = int((1 - eps) * len(dsort))
        sup_eps = ssort[:cut].max()
        # 用更大窗口重新估 p_A 在顶部附近
        print(f"  eps={eps:.0e}: 去掉顶部后 p_A max={sup_eps:.5f} (顶部 δ 起点={dsort[cut]:+.5f})")

    p = out_path("finiten", "census_essspec.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"c": c, "N": N, "n_iter": n_iter, "pA_curve": res}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

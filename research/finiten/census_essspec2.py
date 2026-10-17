# -*- coding: utf-8 -*-
"""R618c: 精确测 sup_ess p_A —— clip 后 δ→0.5^- 的 p_A（去掉伪原子堆积）。

关键: 若 p_A(δ) 在 δ→0.5^- 时 < 1（因分支 B: δ'=1-N 也产生 δ'<0.5 的输出），
则乘法算子 M_{p_A} 的本质谱 [0, sup_ess p_A] < 1 ⟹ 乘法算子+紧扰动框架可证 ρ(T~)<1。
本脚本: clip δ 到 0.5 消除伪原子后, 只看 δ<0.5 连续部分的 p_A(δ) 上确界。
用法: python research/finiten/census_essspec2.py [c] [N]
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
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)

    dnew_all = []; sle1_all = []
    for _ in range(120):
        flat, starts, K = draw_inputs(rng, N, c)
        dp = np.maximum(d[flat], 0.0)
        S = seg_sum(dp, K, starts, N)
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        sle1 = (S <= 1.0).astype(float)
        dnew_all.append(dnew); sle1_all.append(sle1)
    dnew_all = np.concatenate(dnew_all); sle1_all = np.concatenate(sle1_all)

    # 只看 δ < 0.5（去掉 clip 制造的 0.5 堆积）
    cont = dnew_all < 0.5
    dcont = dnew_all[cont]; scont = sle1_all[cont]
    order = np.argsort(dcont, kind='stable')
    dsort = dcont[order]; ssort = scont[order]
    win = 20000
    print(f"连续部分(δ<0.5)粒子占比 = {cont.mean():.5f}")
    print("=== p_A(δ) 分位数曲线 (连续部分, win=%d) ===" % win)
    sup_ess = 0.0
    for q in (0.0, 0.5, 0.9, 0.99, 0.999, 0.9999, 1.0):
        i = min(int(q * (len(dsort) - 1)), len(dsort) - 1)
        lo = max(0, i - win // 2); hi = min(len(dsort), i + win // 2)
        if hi <= lo:
            continue
        pa = ssort[lo:hi].mean(); dd = dsort[lo:hi].mean()
        print(f"  q={q:.4f}  δ={dd:+.5f}  p_A={pa:.5f}")
    # sup_ess p_A: 用最后 1% 质量的滑动窗口（δ→0.5^- 的极限）
    i99 = int(0.99 * (len(dsort) - 1))
    tail = ssort[i99:]
    print(f"\nδ 最高 1% 的 p_A: max={tail.max():.5f} mean={tail.mean():.5f} (δ∈[{dsort[i99]:+.5f},0.5])")
    # 更细: 顶部 0.1% / 0.01%
    for frac in (1e-2, 1e-3, 1e-4):
        i = int((1 - frac) * len(dsort))
        t = ssort[i:]
        print(f"  顶部 {frac:.0e} 质量: p_A max={t.max():.5f} mean={t.mean():.5f}")
    p = out_path("finiten", "census_essspec2.json")
    with open(p, "w") as f:
        json.dump({"c": c, "N": N, "cont_frac": float(cont.mean())}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""第十三轮 · 定理 F 的两项严谨性前提检查.

定理 F 的证明用到两个此前只隐含使用的前提, 本脚本显式检验:

  (R1) 阈值之后的单调性.  一阶矩要覆盖全部 k' >= alpha*n, 需
       sup_{a' >= alpha} g_m(a', c) = g_m(alpha, c),
       即 g_m 在首个零点之后保持为负 (不再回升)。

  (R2) 对边数邻域的连续性.  条件化事件取 A_eps = {|m - cn/2| <= eps n},
       需 sup_{|c'-c| <= eps} g_m(a, c') -> g_m(a, c) (eps -> 0)。
       检验: 偏差关于 eps 线性且系数有界 (连续性由闭式显式可见, 此处定量).

用法: python research/bounds/firstmoment_rigour.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import condmoment as CM  # noqa: E402

CS = (1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0)


def r1_threshold_monotone():
    """首个零点之后 g_m 必须保持为负。"""
    print("[R1] 阈值之后的单调性 (需 sup_{a'>=a_m} g_m < 0)")
    ok = True
    for c in CS:
        am = CM.alpha_m(c)
        if am is None:
            print(f"     c={c:<5} 无零点 (跳过)")
            continue
        grid = np.linspace(am, 0.999999, 400)
        vals = [CM.g_m(float(a), c) for a in grid]
        worst = max(vals)                       # 应 <= 0 (a=am 处约 0)
        # 允许 a=am 附近的求根容差: 只检查 a >= am + 1e-6 的部分
        tail = [v for a, v in zip(grid, vals) if a >= am + 1e-6]
        tail_worst = max(tail) if tail else 0.0
        # 同时检查是否单调递减
        dec = all(b <= a + 1e-12 for a, b in zip(vals, vals[1:]))
        passed = tail_worst < 0
        ok &= passed
        print(f"     c={c:<5} a_m={am:.6f}  零点后最大值 {tail_worst:+.3e}  "
              f"单调递减 {dec}  {'PASS' if passed else 'FAIL'}")
    return ok


def r2_continuity_in_c():
    """g_m(a, c') 在 c' -> c 时的连续性: 偏差线性于 eps 且系数有界。"""
    print("\n[R2] 对边数邻域的连续性 (sup_{|c'-c|<=eps} g_m - g_m(c) ~ L*eps)")
    ok = True
    for c in (3.0, 8.0):
        for a in (0.5, 0.7, 0.9):
            g0 = CM.g_m(a, c)
            Ls = []
            for eps in (0.04, 0.02, 0.01):
                hi = max(CM.g_m(a, c * (1 + eps)), CM.g_m(a, c * (1 - eps)))
                Ls.append((hi - g0) / eps)
            # 系数随 eps 减小而稳定 => 一阶连续 (无 |eps|^gamma, gamma<1 的奇异)
            stable = abs(Ls[-1] - Ls[0]) < 0.6 * max(abs(Ls[-1]), 1e-9) + 1e-3
            ok &= stable
            print(f"     c={c} a={a}: L(0.04)={Ls[0]:+.4f} L(0.02)={Ls[1]:+.4f} "
                  f"L(0.01)={Ls[2]:+.4f}  {'PASS' if stable else 'FAIL'}")
    return ok


def r3_union_bound_over_k():
    """显式核对 union bound: max_{a' >= alpha} g_m(a') == g_m(alpha) (在阈值处)。"""
    print("\n[R3] 对 k' >= alpha n 的 union bound (多项式因子不计入指数率)")
    ok = True
    for c in CS:
        am = CM.alpha_m(c)
        if am is None:
            continue
        grid = np.linspace(am, 1.0, 300)
        m = max(CM.g_m(float(a), c) for a in grid)
        passed = m <= CM.g_m(am, c) + 1e-9
        ok &= passed
        print(f"     c={c:<5} max_{{a'>=a_m}} g_m = {m:+.3e}  "
              f"g_m(a_m) = {CM.g_m(am, c):+.3e}  {'PASS' if passed else 'FAIL'}")
    return ok


if __name__ == "__main__":
    print("=" * 74)
    print("定理 F 的严谨性前提检查")
    print("=" * 74)
    o1, o2, o3 = r1_threshold_monotone(), r2_continuity_in_c(), r3_union_bound_over_k()
    print("\n总判定:", "PASS" if (o1 and o2 and o3) else "FAIL")
    sys.exit(0 if (o1 and o2 and o3) else 1)

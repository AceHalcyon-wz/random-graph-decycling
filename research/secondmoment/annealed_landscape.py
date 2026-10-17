# -*- coding: utf-8 -*-
"""第 11 轮 R11-A · 诱导森林二阶矩的退火-退火地形扫描（纯闭式）。

数学（推导见随机图去环数.md 第三篇 12 节）：
  E[X_a^2]/E[X_a]^2 = Sum_nu summand(nu),  summand 的指数率退火近似为
    R0(nu; a, c) = [H_m(nu) - 2 H(a)] - [nu ln(c nu) + 1/(2c)]
                   - c [(a-nu)^2 - nu^2/2]
  H_m = (nu, a-nu, a-nu, 1-2a+nu) 的多项熵（自然对数），
  fk(nu) = nu ln(c nu) + 1/(2c) 是定理 B 的 F_k(lambda) 指数率, lambda = p/(1-p)。
端点自洽：R0(a) = -g(a)（恒同对项 = 1/E[X]）；g 为定理 B 的 g。

判读：
  max_nu R0 > 0  =>  朴素二阶矩在该 a 被确定性证伪（E[W^2]>=E[W]^2 只会更大）。
  max_nu R0 < 0  =>  退火层面自洽，需进一步测聚类修正 kappa = ln E[W^2]/E[W]^2。

用法: python research/secondmoment/annealed_landscape.py
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling.paths import out as _out  # noqa: E402
from decycling import secondmoment as SM            # noqa: E402

OUT = _out("secondmoment", "annealed_landscape.json")

# 单一实现源：decycling/secondmoment.py（此处保留别名以兼容导入方）
g_rate = SM.mathcore.g_theoremB
fk_rate = SM.fk_rate
Hm = SM.Hm_multinomial
R0 = SM.R0_rate


def scan_c(c, n_a=400, n_nu=800):
    """对给定 c，在 a 网格上求 max_nu R0 与其 argmax。"""
    rows = []
    for a in np.linspace(0.30, 0.999, n_a):
        lo = max(0.0, 2 * a - 1.0)
        nus = np.linspace(lo + 1e-9, a - 1e-12, n_nu)
        vals = np.array([R0(nu, a, c) for nu in nus])
        i = int(np.argmax(vals))
        rows.append((a, vals[i], nus[i], R0(a - 1e-12, a, c)))
    return rows


def main():
    import json
    cs = [1.5, 2.0, 3.0, 4.0, 6.0, 8.0]
    report = {}
    for c in cs:
        rows = scan_c(c)
        # 找 alpha*（g=0）与退火二阶矩边界（max R0 由负转正的交叉）
        a_star = None
        prev = None
        for a in np.linspace(0.30, 0.999, 2000):
            ga = g_rate(a, c)
            if prev is not None and prev[1] > 0 and ga <= 0:
                a_star = a
                break
            prev = (a, ga)
        # 在 a <= alpha* 区间找 max R0 的上确界
        amax, mval, mnu = None, -1e9, None
        for (a, v, nu, endpoint) in rows:
            if a_star is not None and a > a_star:
                continue
            if v > mval:
                amax, mval, mnu = a, v, nu
        report[c] = {
            "alpha_star": a_star,
            "max_R0_over_alpha_le_alpha_star": mval,
            "at_alpha": amax,
            "at_nu": mnu,
            "g_at_that_alpha": g_rate(amax, c),
            "endpoint_R0": rows[int(np.argmin([abs(r[0] - amax) for r in rows]))][3],
        }
        print(f"c={c}: alpha*={a_star:.4f}  max R0 = {mval:+.6f} "
              f"at (a={amax:.4f}, nu={mnu:.4f})  g(a)={g_rate(amax, c):+.6f} "
              f"端点R0(a)={report[c]['endpoint_R0']:+.6f}")
        # 细扫该 c 的几个代表 a
        for a0 in (0.5, 0.7, 0.8, 0.86, 0.9, 0.95):
            if a0 <= (a_star or 0):
                lo = max(0.0, 2 * a0 - 1.0)
                nus = np.linspace(lo + 1e-9, a0 - 1e-12, 2000)
                vals = np.array([R0(nu, a0, c) for nu in nus])
                i = int(np.argmax(vals))
                print(f"    a={a0}: max R0={vals[i]:+.6f} at nu={nus[i]:.4f} "
                      f"(区间 [{lo:.3f},{a0:.3f}]), 端点 -g={-g_rate(a0, c):+.6f}")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=1, ensure_ascii=False)
    print("written:", OUT)


if __name__ == "__main__":
    main()

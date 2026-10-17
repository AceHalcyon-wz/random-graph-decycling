# -*- coding: utf-8 -*-
"""第 11 轮 R11-A3 · 朴素二阶矩失效边界 alpha_2m^0(c) 精确表。

alpha_2m^0(c) = max_nu R0(nu; alpha, c) 的零点（由负转正）。
对每 c：在 [lo, hi] 上二分 alpha，内层对 nu 细网格取 max。
输出：alpha_2m^0、argmax nu*、该点的 g（E[X] 的指数率，应远大于 0 ——
说明期望爆炸而存在性失败，即凝聚），与 alpha*、1-theta_RS、SA 的对照。
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling.paths import out as _out  # noqa: E402
from decycling.mathcore import alpha_star            # noqa: E402
from research.secondmoment.annealed_landscape import R0, g_rate         # noqa: E402

OUT = _out("secondmoment", "alpha2m.json")

THETA_RS = {1.5: None, 2.0: 0.0290, 3.0: 0.1150, 4.0: 0.1916, 5.0: 0.2552,
            6.0: 0.3100, 8.0: 0.3949}   # 第 9 轮（c=2 已被证伪，仅作参照）
SA = {1.5: 0.0139, 2.0: 0.0520, 3.0: 0.1408, 4.0: 0.2210, 6.0: 0.3429,
      8.0: 0.4286}


def maxR0(alpha, c, n_nu=4000):
    lo = max(0.0, 2 * alpha - 1.0)
    nus = np.linspace(lo + 1e-10, alpha - 1e-12, n_nu)
    vals = np.array([R0(nu, alpha, c) for nu in nus])
    i = int(np.argmax(vals))
    return vals[i], nus[i]


def main():
    rep = {}
    for c in (1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0):
        lo, hi = 0.3, 0.999
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            v, _ = maxR0(mid, c)
            if v > 0:
                hi = mid
            else:
                lo = mid
        a2m = 0.5 * (lo + hi)
        v, nu = maxR0(a2m, c)
        astar = alpha_star(c)
        row = dict(c=c, alpha_2m0=a2m, nu_star=nu, g_at_boundary=g_rate(a2m, c),
                   alpha_star=astar,
                   gap_alpha_star_minus_2m=astar - a2m,
                   one_minus_theta_RS=(None if THETA_RS.get(c) is None
                                       else 1 - THETA_RS[c]),
                   one_minus_SA=(None if c not in SA else 1 - SA[c]),
                   phi_lower_bound_from_2m=1 - a2m)
        rep[c] = row
        trs = row["one_minus_theta_RS"]
        print(f"c={c}: alpha_2m^0={a2m:.4f} (nu*={nu:.4f}, g={row['g_at_boundary']:.4f})  "
              f"alpha*={astar:.4f}  1-theta_RS={trs if trs is None else round(trs, 4)}  "
              f"1-SA={row['one_minus_SA']}")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rep, f, indent=1)
    print("written:", OUT)


if __name__ == "__main__":
    main()

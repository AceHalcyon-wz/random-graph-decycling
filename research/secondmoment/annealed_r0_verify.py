# -*- coding: utf-8 -*-
"""第 11 轮 R11-A2 · R0 装配的有限 n 精确验证。

退火求和项（在 E[W^2]=E[W]^2 处取值，对真和为下界）：
  summand_ann(j) = [C(n;j,k-j,k-j,n-2k+j)/C(n,k)^2] (1-p)^{DK} / F_j(lam)
精确可算（lgamma + egf.logA_table）。比较 (1/n) ln summand_ann 与 R0(nu)
在 n = 100..800 的偏差（应 ~O(ln n / n) 收敛）。
"""
import math
import os
import sys
from math import lgamma, log1p

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling.paths import out as _out  # noqa: E402
from decycling import egf as egf_mod                      # noqa: E402
from research.secondmoment.annealed_landscape import R0, g_rate              # noqa: E402

OUT = _out("secondmoment", "r0_verify.json")


def ln_multinomial_ratio(n, k, j):
    """ln [C(n;j,k-j,k-j,n-2k+j)/C(n,k)^2]."""
    a = (lgamma(n + 1) - lgamma(j + 1) - 2 * lgamma(k - j + 1)
         - lgamma(n - 2 * k + j + 1))
    b = 2 * (lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1))
    return a - b


def exact_ann_summand_ln(n, k, j, c, lnA_j):
    p = c / n
    lam = p / (1 - p)
    dK = (2 * k - j) * (2 * k - j - 1) // 2 - 2 * (k * (k - 1) // 2)
    # F_j(lam) = lam^j * j! * [u^j] exp(T(u)/lam)；logA_table 只给 [u^j]（不含 j!）
    lnF_j = j * math.log(lam) + lgamma(j + 1) + lnA_j
    return ln_multinomial_ratio(n, k, j) + dK * log1p(-p) - lnF_j


def main():
    import json
    report = {}
    for c in (2.0, 3.0, 6.0):
        # 取 alpha 略低于 alpha*（E[X] 仍大）的代表点
        al = None
        for a in np.linspace(0.5, 0.999, 2000):
            if g_rate(a, c) < 0.02:      # 离一阶矩阈值稍内侧
                al = a
                break
        for n in (100, 200, 400, 800):
            k = int(round(al * n))
            p = c / n
            lam = p / (1 - p)
            lnA = egf_mod.logA_table(k, lam)
            lo = max(0, 2 * k - n)
            js = np.arange(lo, k + 1)
            vals = np.array([exact_ann_summand_ln(n, k, int(j), c, lnA[int(j)])
                             for j in js])
            i = int(np.argmax(vals))
            jstar, sstar = int(js[i]), float(vals[i])
            nu_star = jstar / n
            r0_star = R0(nu_star, k / n, c)
            # 全网格 Linf 偏差
            r0_all = np.array([R0(int(j) / n, k / n, c) for j in js])
            dev = vals / n - r0_all
            key = f"c={c},n={n},alpha={k / n:.3f}"
            report[key] = {
                "argmax_j_over_n": nu_star,
                "summand_ln_over_n": sstar / n,
                "R0_at_same_nu": r0_star,
                "diff_at_argmax": sstar / n - r0_star,
                "Linf_dev_over_grid": float(np.max(np.abs(dev))),
                "mean_dev": float(np.mean(dev)),
            }
            print(f"{key}: argmax nu={nu_star:.4f}  (1/n)ln={sstar / n:+.6f}  "
                  f"R0={r0_star:+.6f}  差={sstar / n - r0_star:+.6f}  "
                  f"Linf={np.max(np.abs(dev)):.6f}")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=1)
    print("written:", OUT)


if __name__ == "__main__":
    main()

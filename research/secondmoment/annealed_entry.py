# -*- coding: utf-8 -*-
"""第 10 轮 R10-B · 诱导森林的退火二阶矩 —— 历史留档（薄封装）。

## 作废与替代（第 11 轮）

本文件第 10 轮初版的加权树函数 EGF 有两处概念性错误，第 11 轮已查明并修复：
1. **单变量坍缩**：把多类型 EGF（核节点各用 z_i、单点用 y）错误坍缩为单
   变量 t，对可区分顶点重复计数（test 0 差 33.9 倍）。
2. **核-核边未禁**：扩展森林若在两个 g_J 分量间连边，其 J-限制严格大于
   g_J，导致对 (F_S, F_T) 按 g_J 的子森林重复计数（test B 差 1.4~18 倍）。
另外 `_exp_series` 的 y 分级导数递推会丢失 (mask, 0) 型左因子（孤立核
节点项），已改为幂和形式。

正确实现已下沉核心库 **`decycling/secondmoment.py`**（多变量 (z,y)-EGF，
R_i = z_i exp(lam s_i R_s)、R_s = y prod_j(1+lam s_j R_j) exp(lam R_s)，
禁核-核边；test A/B 经暴力枚举钉死到 6.6e-12，见
`research/secondmoment/annealed_w_machine.py` 与 `decycling_results/secondmoment/w_machine.json`）。
二阶矩率机器 R0 亦在库中（`R0_rate` / `alpha_2m0`），
第 11 轮结果：`decycling_results/secondmoment/alpha2m.json`。

本文件保留仅为第 10 轮留档可复跑；新工作一律使用核心库。
以下 test 转调核心库（与第 11 轮 test A/B 等价）。
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling import secondmoment as SM            # noqa: E402


def test():
    print("== round10 留档 test（转调 decycling/secondmoment.py）==")
    worst = 0.0
    for sizes, u in [([2], 2), ([3, 2], 2), ([2, 2, 2], 1)]:
        for lam in (0.13, 0.41):
            f1 = SM.weighted_forest_count(sizes, u, lam)
            f2 = SM.brute_weighted_forest(list(sizes) + [1.0] * u, lam,
                                          forbid_first=len(sizes))
            dev = abs(f1 / f2 - 1)
            worst = max(worst, dev)
            print(f"  W sizes={sizes} u={u} lam={lam}: 比值={f1 / f2:.12f}")
    for (j, k) in ((2, 4), (3, 5)):
        for lam in (0.21, 0.5):
            b1 = SM.B_jk_exact(j, k, lam)
            b2 = SM.brute_pair_count(j, k, lam)
            dev = abs(b1 / b2 - 1)
            worst = max(worst, dev)
            print(f"  B j={j} k={k} lam={lam}: 比值={b1 / b2:.12f}")
    print(f"worst dev = {worst:.3e}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "test":
        test()

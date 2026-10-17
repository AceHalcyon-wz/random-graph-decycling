# -*- coding: utf-8 -*-
"""
第 2 轮的关键验证：连续流体策略在**显式有限 n 图**上是否真的达到流体检算值？

这是决定性检验：若流体计算有误（例如二项稀疏或核递归用错），有限 n 实现
不可能复现 0.1407 (c=3) 这样的数值。

有限 n 实现（每轮都带完整证书语义）：
  1. 取当前存活图的 2-核
  2. 删掉核内按当前核度从高到低的前 m 个顶点（m = max(1, round(q * |核|))）
  3. 回到 1，直到核空
  4. 逐环删一个端点封盖 -> 真正无圈的证书（独立并查集验证）

对照：现行离散 sweep（每轮整删最高度类）。
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import graphs as gr


def _run(c, n, seed, q=None, mode="frac"):
    """mode='frac': 每轮删前 q 比例; mode='sweep': 每轮整删最高度类."""
    rng = np.random.default_rng(seed)
    u, v = gr.gen_er(n, c, rng)
    start, nbr = gr.build_csr(n, u, v)

    deleted = np.zeros(n, dtype=bool)
    alive = np.ones(n, dtype=bool)
    core, cdeg = gr.peel_core(start, nbr, alive)
    alive = core
    rounds = 0
    while True:
        cd = cdeg.copy()
        cd[~alive] = 0
        if alive.sum() == 0 or cd.max() < 2:
            break
        idx = np.flatnonzero(alive)
        deg = cd[idx]
        if mode == "sweep":
            J = int(deg.max())
            kill_idx = idx[deg >= J]
        else:
            m = max(1, int(round(q * len(idx))))
            order = np.argsort(-deg, kind="stable")
            kill_idx = idx[order[:m]]
        kill = np.zeros(n, dtype=bool)
        kill[kill_idx] = True
        deleted |= kill
        alive = alive & ~kill
        alive, cdeg = gr.peel_core(start, nbr, alive)
        rounds += 1
    surv = ~deleted
    _, ne0, nv0, comp0 = gr.is_forest(u, v, surv)
    resid = ne0 - nv0 + comp0
    surv, extra = gr.cap_cycles(u, v, surv)
    ok, ne, nv, comp = gr.is_forest(u, v, surv)
    return int(n - surv.sum()), bool(ok), rounds, int(resid)


if __name__ == "__main__":
    n = 60000
    print(f"n={n}, 每格为 删除密度 (有效证书 / 封盖前残余环数 / 轮数)")
    print(f"{'c':>4} {'sweep(离散)':>26} " + " ".join(f"{'q=' + str(q):>22}" for q in (0.05, 0.02, 0.01, 0.005)))
    for c in (1.5, 3.0, 8.0):
        d0, ok0, r0, e0 = _run(c, n, 1, mode="sweep")
        cells = [f"{d0 / n:.5f} [{ok0}] {r0:3d}r/{e0}c"]
        for q in (0.05, 0.02, 0.01, 0.005):
            d, ok, r, e = _run(c, n, 1, q=q, mode="frac")
            cells.append(f"{d / n:.5f} [{ok}] {r:3d}r/{e}c")
        print(f"{c:4.1f} " + " ".join(f"{x:>26}" for x in cells), flush=True)

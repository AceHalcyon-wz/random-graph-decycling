# -*- coding: utf-8 -*-
"""
第 3 轮：连续策略的**有限 n 独立验证**.

这是不依赖任何流体假设的第二条路径: 在显式随机图上跑自适应批量贪心 ——
每轮取当前 2-核中核度最高的一小批顶点删掉, 每轮后完整重新剥叶, 直到核空,
再逐环封盖成无圈证书 (独立并查集验证).

与流体 ODE 的对应关系: 批大小取 B = max(1, |核| // BATCH_DIV), 故相对步长
<= 1/BATCH_DIV, 而核缩小时 B 自动降为 1 (退化为逐个删). 这近似 eps -> 0 的
连续极限, 且**不**需要 q 的外推 —— 逐个删就对应 eps = 1/n -> 0.

对照: 同 n 同种子下的现行离散 sweep (每轮整删最高度类).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import graphs as gr

BATCH_DIV = 2000


def run(c, n, seed, mode="top", batch_div=BATCH_DIV):
    """mode='top': 自适应批量贪心; mode='sweep': 每轮整删最高度类."""
    rng = np.random.default_rng(seed)
    u, v = gr.gen_er(n, c, rng)
    start, nbr = gr.build_csr(n, u, v)

    alive = np.ones(n, dtype=bool)
    alive, cdeg = gr.peel_core(start, nbr, alive)
    deleted = np.zeros(n, dtype=bool)
    rounds = 0
    while True:
        cd = cdeg.copy()
        cd[~alive] = 0
        idx = np.flatnonzero(alive)
        if idx.size == 0 or cd.max() < 2:
            break
        deg = cd[idx]
        if mode == "sweep":
            kill_idx = idx[deg >= int(deg.max())]
        else:
            B = max(1, len(idx) // batch_div)
            order = np.argsort(-deg, kind="stable")
            kill_idx = idx[order[:B]]
        kill = np.zeros(n, dtype=bool)
        kill[kill_idx] = True
        deleted |= kill
        alive = alive & ~kill
        alive, cdeg = gr.peel_core(start, nbr, alive)
        rounds += 1
    surv = ~deleted
    _, ne0, nv0, comp0 = gr.is_forest(u, v, surv)
    resid = ne0 - nv0 + comp0             # 封盖前的残余独立环数
    surv, extra = gr.cap_cycles(u, v, surv)
    ok, ne, nv, comp = gr.is_forest(u, v, surv)
    return int(n - surv.sum()), bool(ok), rounds, int(resid), int(extra)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", default="60000,240000")
    ap.add_argument("--cs", default="1.5,3.0,8.0")
    ap.add_argument("--seeds", default="1,2,3")
    ap.add_argument("--div", type=int, default=BATCH_DIV)
    a = ap.parse_args()
    ns = [int(x) for x in a.n.split(",")]
    cs = [float(x) for x in a.cs.split(",")]
    seeds = [int(x) for x in a.seeds.split(",")]

    for n in ns:
        print(f"\n=== n={n} (BATCH_DIV={a.div}) ===")
        print(f"{'c':>4} {'seed':>5} {'sweep':>10} {'top(贪心)':>12} {'top/sweep':>10} "
              f"{'轮数':>6} {'残余环':>7} {'有效':>6}")
        for c in cs:
            for sd in seeds:
                d0, ok0, r0, e0, _ = run(c, n, sd, mode="sweep")
                d1, ok1, r1, e1, _ = run(c, n, sd, mode="top", batch_div=a.div)
                print(f"{c:4.1f} {sd:5d} {d0 / n:10.5f} {d1 / n:12.5f} "
                      f"{d1 / d0:10.4f} {r1:6d} {e1:7d} {str(ok1):>6}", flush=True)

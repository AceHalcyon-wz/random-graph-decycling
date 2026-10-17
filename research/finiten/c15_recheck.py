# -*- coding: utf-8 -*-
"""
第 4 轮：c = 1.5 一点的大 n 多种子复核（有限 n 复核遗留, 见随机图去环数.md 第五篇 20 节）。

背景：第 3 轮有限 n 验证中 c=1.5 偏差 -0.6%~-0.05% 且在 n=6e4 与 2.4e5 之间
不收敛（-1.44% → +1.45%），当时判定为临界涨落主导（核质量只有 ~1.3e4 @6e4）。
本脚本在 n = 1e6（核 ~2.2e5，涨落再缩 ~4 倍）上跑 8 个种子，检验：
  H0: 各种子均值与流体值 u_oo(1.5) = 0.013504 在 2 sigma 内一致（纯噪声）。
  H1: 存在系统性偏差（则流体 ODE 或有限 n 实现在 c<2 处有未建模效应）。

同时记录种子间核质量 n2 的相对涨落，用于把"临界涨落"定量化。
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import graphs as gr
from decycling import mathcore as mc
from research.finiten.fluid_finiten_verify import run

if __name__ == "__main__":
    n = 1_000_000
    c = 1.5
    seeds = list(range(1, 9))
    fluid = mc.u_fluid_extrap(c)

    rows = []
    for sd in seeds:
        d1, ok, rounds, resid, extra = run(c, n, sd, mode="top")
        # 同种子核质量（用于涨落定量）
        rng = np.random.default_rng(sd)
        u, v = gr.gen_er(n, c, rng)
        start, nbr = gr.build_csr(n, u, v)
        alive = np.ones(n, dtype=bool)
        alive, _ = gr.peel_core(start, nbr, alive)
        n2 = int(alive.sum())
        frac = d1 / n
        rows.append((sd, frac, ok, rounds, resid, n2))
        print(f"seed={sd}  top={frac:.6f}  fluid={fluid:.6f}  "
              f"dev={100 * (frac - fluid) / fluid:+.2f}%  rounds={rounds}  "
              f"resid_cycles={resid}  extra={extra}  n2={n2}  valid={ok}",
              flush=True)

    fr = np.array([r[1] for r in rows])
    n2s = np.array([r[5] for r in rows], dtype=float)
    mean, std = fr.mean(), fr.std(ddof=1)
    sem = std / np.sqrt(len(fr))
    print(f"\nn={n} c={c} seeds={len(fr)}")
    print(f"top mean={mean:.6f} std={std:.6f} sem={sem:.6f}")
    print(f"fluid  ={fluid:.6f}  dev={100 * (mean - fluid) / fluid:+.3f}%  "
          f"(|dev|/sem={abs(mean - fluid) / sem:.2f} sigma)")
    print(f"n2 mean={n2s.mean():.0f} rel_fluct={100 * n2s.std(ddof=1) / n2s.mean():.3f}%")
    print(f"all certificates valid: {all(r[2] for r in rows)}")

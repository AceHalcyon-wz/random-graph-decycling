# -*- coding: utf-8 -*-
"""第 4 轮 a1：单实例 ER 上的阻尼 loopy BP + Bethe 熵。

> **第 9 轮重写**：原实现的 run_bp/measure 按 src 分组聚合输入，属槽位
> 定向 bug（消息 (i→j) 的输入是"进入 i 的消息"，应按 dst 聚合；树上
> 偏差 ~16%，且在 |λ_相干|>1 时伪造"周期-2 失稳"）。第 4 轮据此报的
> "β≥1 实例 BP 进入持续周期-2 循环"**作废**，以第 9 轮重跑为准
> （随机图去环数.md 第四篇 15 节）。实现已下沉为核心库
> cavity.instance_bp_build / instance_bp_run / instance_bp_measure
> （树精确性由 tests/test_decycling.py::test_cavity_instance_bp_on_trees 钉死）。

恒等式（避免逐边输入列表，全 O(E)）：
  T_i = Σ_{k∈∂i} lnQ_{k→i},  R_i = Σ_{k∈∂i} (1−q0_{k→i})/Q_{k→i}
  z_i = e^{−β} + ∏_k Q_k·(1 + R_i)
  wR_p = exp(T_i − lnQ_{rev(p)});  wX_p = wR_p·(R_i − r|_{rev(p)}), r=(1−q0)/Q
  q0'_p = e^{−β}/Z_p, qR'_p = wR_p/Z_p, Z_p = e^{−β} + wR_p + wX_p
  z_ij = q0q0 + (1−q0_i)(q0_j+qR_j) + (1−q0_j)(q0_i+qR_i)

用法：python research/statphys/instance_bp_er.py c=10 beta=0.5,1,2,4,8,12,14,16
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling.paths import out as _out  # noqa: E402


def build_er(n, c, seed=0):
    """简单图 ER 实例（复用核心库 gen_er 去重采样）。

    > **第 9 轮修正**：本文件此前的 run_bp/measure 按 src 分组聚合输入，
    > 属槽位定向 bug（消息 (i→j) 的输入是"进入 i 的消息"，应按 dst 聚合；
    > 树上偏差 ~16%，且在 |λ_相干|>1 时伪造"周期-2 失稳"——第 4/6/7 轮
    > 所有"实例 BP 在 β≳1 振荡/不收敛"的观察均受其污染，详见随机图去环数.md 第四篇 15 节；原求解记录
    > 第 21 节）。现改用核心库 cavity.instance_bp_build / instance_bp_run
    > / instance_bp_measure（树精确性由 tests 钉死）。
    """
    from decycling.graphs import gen_er
    from decycling import cavity as cv
    rng = np.random.default_rng(seed)
    u, v = gen_er(n, c, rng)
    g = cv.instance_bp_build(n, u, v)
    deg = (g["start"][1:] - g["start"][:-1]).astype(float)
    g["deg"] = deg
    g["c"] = c
    return g


def run_bp(g, beta, iters=5000, tol=1e-11, damp=0.5, seed=0, init=None):
    """核心库实例 BP 的薄封装（第 9 轮起 = cavity.instance_bp_run）。"""
    from decycling import cavity as cv
    q0, qR, it, diff, conv = cv.instance_bp_run(
        g, beta, iters=iters, tol=tol, damp=damp, seed=seed, init=init)
    return q0, qR, it, conv


def measure(g, q0, qR, beta):
    """核心库实例量测的薄封装（第 9 轮起 = cavity.instance_bp_measure）。"""
    from decycling import cavity as cv
    return cv.instance_bp_measure(g, q0, qR, beta, edgefac=g["c"] / 2.0)


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    c = float(args.get("c", 10))
    betas = [float(x) for x in args.get("beta", "0.5,1,2,4,8,12,14,16").split(",")]
    n = int(float(args.get("n", 2e5)))
    g = build_er(n, c, seed=0)
    print(f"ER c={c} n={n}: edges={len(g['src'])}, mean_deg={g['deg'].mean():.3f}")
    rows = []
    init = None
    for beta in betas:
        t0 = time.time()
        q0, qR, it, conv = run_bp(g, beta, init=init, seed=1)
        init = (q0, qR)
        m = measure(g, q0, qR, beta)
        rows.append(dict(beta=beta, iters=it, converged=conv, **m,
                         q0_mean=float(q0.mean()), qR_mean=float(qR.mean())))
        print(f"beta={beta:5.1f} it={it:5d} conv={conv} Phi={m['phi']:+.5f} "
              f"e={m['e']:.5f} s={m['s']:+.5f} rho={m['rho']:.5f} "
              f"({time.time()-t0:.1f}s)", flush=True)
    out = _out("cavity", "instance_bp.json")
    data = {}
    if os.path.exists(out):
        try:
            data = json.loads(open(out, encoding="utf-8").read())
        except Exception:
            data = {}
    data[f"er{c}"] = dict(c=c, n=n, rows=rows)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""第 8 轮 · RR 图上的单实例 loopy BP 收敛性（对论文 β_d 的直接检验）。

> **第 9 轮重写**：原实现的槽位定向有误（按 src 聚合输入；正确做法是按
> dst 聚合"进入 i 的消息"），树上偏差 ~16%，且在 |λ_相干|>1 时伪造
> "周期-2 失稳"。第 8 轮本脚本得到的"K=3/10/16 实例普遍振荡"结论
> **作废**，以本轮重跑为准（随机图去环数.md 第四篇 15 节）。
> 实现已下沉为核心库 cavity.instance_bp_build / instance_bp_run
> （树精确性回归 tests/test_decycling.py::test_cavity_instance_bp_on_trees）。

## 阻尼的选择（相干翻转乘数）
RS 不动点的相干特征值为负（翻转模），λ_相干(16,3.0)=−3.47、
λ_相干(16,3.64)=−3.87。阻尼乘数 = damp·μ+(1−damp)（damp 为新值权重），
收敛要求 damp < 2/(1+|μ|)：β=3.0 需 damp<0.45，β=3.64 需 damp<0.41。
本脚本用 damp ∈ {0.0, 0.3} 双档。

判据：max|Δ msg| < 1e−9 为收敛；否则记录末变化量（识别周期-2 或振荡）。

用法: python research/statphys/instance_bp_rr.py [n=20000] [iters=1500]
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import cavity as cv                 # noqa: E402
from decycling import graphs as gr                 # noqa: E402
from decycling.paths import out as _out            # noqa: E402


def build_rr(n, d, seed=0):
    """RR 简单图 → 实例 BP 数据结构（核心库 instance_bp_build）。

    第 9 轮两处修复：
    1. d≥6 时纯拒绝采样的接受率 ~e^{−(d²−1)/4} 实际不可用，
       改用双边交换 MCMC（graphs.sample_regular_edges_swap）。
    2. **槽位定向 bug**（重大）：本函数此前的本地实现按 src 分组聚合
       输入，而消息 (i→j) 的 BP 输入是"进入 i 的消息"（应按 dst 聚合）。
       错误实现树上偏差 ~16%，且在 |λ_相干|>1 时伪造"周期-2 失稳"
       （第 8 轮全部实例振荡结论均受其污染，详见随机图去环数.md 第四篇 15 节）。
       现改用核心库 cavity.instance_bp_build / instance_bp_run
       （经 tests/test_decycling.py::test_cavity_instance_bp_on_trees
       与树精确解逐消息钉死）。
    """
    rng = np.random.default_rng(seed)
    if d >= 6:
        u, v = gr.sample_regular_edges_swap(n, d, rng)
    else:
        u, v = gr.sample_regular_edges(n, d, rng)
    g = cv.instance_bp_build(n, u, v)
    g["deg"] = d
    return g


def run_bp(g, beta, iters=1500, tol=1e-10, damp=0.0, seed=0, init=None):
    """核心库实例 BP 的薄封装（第 9 轮起 = cavity.instance_bp_run）。"""
    return cv.instance_bp_run(g, beta, iters=iters, tol=tol, damp=damp,
                              seed=seed, init=init)


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    n = int(float(args.get("n", 20000)))
    iters = int(float(args.get("iters", 1500)))
    CASES = [(3, (1.0, 4.0, 8.0)), (10, (0.25, 1.0, 3.0)),
             (16, (0.25, 1.0, 3.0, 3.64))]
    out = {}
    print("== RR 单实例 loopy BP 收敛性（第 9 轮修复实现；"
          "damp=0 与 damp=0.3 双档）==")
    print("   C=收敛(残差<1e-9) / O=不收敛;  括号为末残差")
    for K, betas in CASES:
        g = build_rr(n, K, seed=0)
        print(f"\n  --- K={K} (n={n}, E={len(g['src'])//2}) ---")
        for beta in betas:
            row = {}
            for damp in (0.0, 0.3):
                t0 = time.time()
                q0, qR, it, diff, conv = run_bp(g, beta, iters=iters,
                                                damp=damp, seed=1)
                row[f"damp{damp}"] = dict(conv=bool(conv), iters=int(it),
                                          diff=float(diff))
            c0 = row["damp0.0"]["conv"]
            c5 = row["damp0.3"]["conv"]
            tag = "C" if (c0 or c5) else "O"
            print(f"    β={beta:5.2f}  {tag}  damp0: "
                  f"{'conv' if c0 else 'osc '} it={row['damp0.0']['iters']:5d} "
                  f"res={row['damp0.0']['diff']:.2e} | damp0.3: "
                  f"{'conv' if c5 else 'osc '} it={row['damp0.3']['iters']:5d} "
                  f"res={row['damp0.3']['diff']:.2e}  ({time.time()-t0:.0f}s)",
                  flush=True)
            out[f"K{K}_b{beta}"] = row
    path = _out("cavity", "instance_bp_rr.json")
    import json
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {path}")


if __name__ == "__main__":
    main()

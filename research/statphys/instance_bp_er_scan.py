# -*- coding: utf-8 -*-
"""第 7 轮 · 单实例 loopy BP 的收敛性扫描 —— 定位 β_d(c)（R7-C）。

> **第 9 轮修正与重解读**：本脚本经 instance_bp_er 导入的实例 BP
> 原有槽位定向 bug（按 src 聚合；正确应按 dst 聚合"进入 i 的消息"），
> 第 7 轮据此报的 β_d(c) ∈ (0.5, 2] 表**作废**——那些"周期-2 失稳"中
> 混入了实现伪影。且原阻尼档 damp=0.5/0.9（新值权重）对强翻转模
> （|μ_flip|~3.5）乘数仍 >1，属阻尼不足；本轮改为 damp ∈ {0.3, 0.5}
> （收敛条件 damp < 2/(1+|μ|)，见随机图去环数.md 第四篇 15 节）。
> 现实现 = 核心库 cavity.instance_bp_run（树精确性经 tests 钉死）。

## 判据
  * converged: max|Δ msg| < 1e-9
  * oscillating: 不收敛但消息变化量稳定在非零值（周期-2）
判定 β_d(c) = 使 BP 首次不收敛的 β（取双档阻尼下都不收敛的最左 β，
以避免阻尼不足造成的假失稳）。

用法: python research/statphys/instance_bp_er_scan.py [n=30000] [iters=800]
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling.paths import out as _out                     # noqa: E402
from research.statphys.instance_bp_er import build_er, measure, run_bp  # noqa: E402


def one(c, beta, n, iters, damp, seed=0, init=None):
    g = build_er(n, c, seed=seed)
    q0, qR, it, conv = run_bp(g, beta, iters=iters, damp=damp, seed=1,
                              init=init)
    m = measure(g, q0, qR, beta)
    return dict(converged=bool(conv), iters=int(it), damp=damp,
                phi=float(m["phi"]), e=float(m["e"]), s=float(m["s"]),
                q0_mean=float(q0.mean()), qR_mean=float(qR.mean()))


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    n = int(float(args.get("n", 30000)))
    iters = int(float(args.get("iters", 800)))
    CS = (1.5, 3.0, 5.0, 8.0, 10.0)
    BETAS = (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0)
    out = {}
    print("== 单实例 loopy BP 收敛性 (n=%d, iters=%d) ==" % (n, iters))
    print("   C=收敛 / O=周期-2 振荡;  括号内为 e(β)=⟨q0_i⟩")
    hdr = f"{'c':>6}" + "".join(f"{('β='+format(b, '.1f')):>15}" for b in BETAS)
    print(hdr)
    for c in CS:
        row = []
        for beta in BETAS:
            r03 = one(c, beta, n, iters, 0.3)
            r05 = one(c, beta, n, iters, 0.5)
            conv = r03["converged"] or r05["converged"]
            r = r03 if r03["converged"] else r05
            row.append(dict(beta=float(beta), converged=conv,
                            d03=r03, d05=r05))
            out[f"c{c}_b{beta}"] = dict(converged=conv, d03=r03, d05=r05)
        cells = "".join(
            f"{('C' if r['converged'] else 'O') + format(r['d03']['e'] if r['d03']['converged'] else r['d05']['e'], '.4f'):>15}"
            for r in row)
        print(f"{c:6.1f}{cells}", flush=True)
        bd = next((r["beta"] for r in row if not r["converged"]), None)
        prev = next((r["beta"] for r in reversed(row)
                     if r["beta"] != bd and r["converged"]), None)
        print(f"        → β_d({c}) ∈ ({prev}, {bd}]" if bd
              else f"        → β_d({c}) > {BETAS[-1]} (全部收敛)")

    path = _out("cavity", "instance_bp_er_scan.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {path}")


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"({time.time() - t0:.0f}s)")

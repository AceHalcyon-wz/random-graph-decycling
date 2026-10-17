# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 PRE-1L/2L：θ_RS(11/12) 的轻量单 seed 探针（为 R908-A 的误差棒）。

动机（D-62/D-69）：`theta_rs_refine.py --d 11/12` 已耗 3h20m CPU 仍未落盘（第二次长时无产物），
而 R908-A 的预注册判读只需要"θ 在危机点的估计 + 跨 seed 误差棒"。本脚本：
  · 复用同一 `regular_theta_rs.measure`（D-16 一致，不换机器口径）；
  · **暖启动括号**：用已知 β*（来自首 seed 的终值）在 [β*−0.6, β*+0.6] 内二分（8 次），
    省去 10 点全局预扫描 ⟹ 单 seed 约 1/3 成本；
  · 输出名带 tag（`theta_rs_light_d{d}_s{seed}.json`），**不与 refine 的固定文件名冲突**（D-69）。
用法: python research/statphys/probe_theta_rs_light.py [d] [beta_star] [seeds] [N]
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from research.statphys.regular_theta_rs import measure  # noqa: E402


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    bstar0 = float(sys.argv[2]) if len(sys.argv) > 2 else 10.509
    seeds = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else "22,33")]
    N = int(sys.argv[4]) if len(sys.argv) > 4 else 65536
    rows = []
    for seed in seeds:
        lo, hi = bstar0 - 0.6, bstar0 + 0.6
        for _ in range(8):
            mid = 0.5 * (lo + hi)
            r = measure(d, mid, N, 800, 80, seed)
            if r["s"] > 0:
                lo = mid
            else:
                hi = mid
        bstar = 0.5 * (lo + hi)
        r = measure(d, bstar, N, 800, 80, seed)
        row = {"d": d, "seed": seed, "N": N, "beta_star": bstar,
               "theta_RS": float(r["e"]), "s_at_bstar": float(r["s"]),
               "bracket": [lo, hi]}
        rows.append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)
    vals = np.array([r["theta_RS"] for r in rows])
    rep = {"task": "PRE-1L/2L", "d": d, "N": N, "rows": rows,
           "theta_mean": float(vals.mean()),
           "theta_std": float(vals.std(ddof=1)) if len(vals) > 1 else None,
           "beta_mean": float(np.mean([r["beta_star"] for r in rows]))}
    tag = f"d{d}_s{'_'.join(str(s) for s in seeds)}"
    p_out = out("cavity", f"theta_rs_light_{tag}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 40)
    print(json.dumps({k: rep[k] for k in ("d", "theta_mean", "theta_std", "beta_mean")},
                     ensure_ascii=False))
    print("->", p_out)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-3：M2 窗口探针（R907-A / R917 预注册情景 (a)/(b) 的可执行版）。

预注册内容（权威文档 §7.2 F5 行 + R907-A + R917）：
  C3 窗口 (κ_q, α₁) 宽度 = δ(d) = θ_RS(d) − b(d)；探针 = κ 扫描下的 ratio_pf(κ) 与"对象猎取"。
本任务同时给出**精度预算裁决**（D-24）：
  κ 的可分辨分辨率 = 1/n（枚举载体）⟹ 分辨 δ(d) 需 n ≳ 1/δ(d)：
  d = 6：δ = 3.84e-4 ⟹ n ≳ 2600（2^n 枚举绝不可行）；d = 5：δ ≈ −7e-5（窗口为空）。
  ⟹ **预注册的"窗口内扫描"在枚举载体的规模上限（n ≤ 26）上不可判决**；可执行形态 = 在 κ_q 邻域
     做 ±Δ 的**周线扫描**（测 ratio 是否在 κ_q 处立即起爆）+ R807-A 塌缩对照（ratio_pf ≈ ratio_f）
     + R907-B 基线核对（条件化重叠 vs κ²n 基线、鸽笼地板 2κ−1）。
用法: python research/finiten/verify_m2window.py [d] [n1,n2,n3] [seeds] [offsets]
输出：decycling_results/finiten/verify_m2window_d<d>.json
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
from decycling.graphthy.graphs import sample_regular_edges_swap  # noqa: E402
from research.finiten.regular_secondmoment_pf import subset_counts  # noqa: E402

THETA_RS = {5: 0.378374, 6: 0.423004, 7: 0.461610}
B_LOWER = {5: 0.37844, 6: 0.42262, 7: 0.46002}


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    ns = [int(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else [20, 22, 24])]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    offs = [int(x) for x in (sys.argv[4].split(",") if len(sys.argv) > 4 else [-1, 0, 1])]

    theta = THETA_RS[d]
    b_d = B_LOWER.get(d, theta)
    kq = 1.0 - theta          # κ_q = 1 − θ_RS(d)
    a1 = 1.0 - b_d            # α₁ = 1 − b(d)
    delta = a1 - kq
    rep = {"task": "NUM-3", "d": d, "theta_RS": theta, "b_d": b_d,
           "kappa_q": kq, "alpha_1": a1, "delta": delta,
           "resolution": {"kappa_resolution": "1/n（枚举载体）",
                          "n_needed_for_delta": (1.0 / delta if delta > 0 else None),
                          "verdict": ("窗口 δ 在 n ≤ 26 的枚举载体上不可分辨（预注册探针不可判决，D-24）"
                                      if delta > 0 and delta * 26 < 1 else "窗口可分辨")},
           "rows": [], "failures": []}
    print(json.dumps({"d": d, "kappa_q": kq, "alpha_1": a1, "delta": delta}, indent=1))

    for n in ns:
        k0 = int(round(kq * n))
        for off in offs:
            k = k0 + off
            if not (0 < k < n):
                continue
            fs, ps = [], []
            for sd in range(seeds):
                rng = np.random.default_rng(9100 + 100 * n + 17 * d + sd)
                u, v = sample_regular_edges_swap(n, d, rng)
                xf, xp = subset_counts(n, u, v, k)
                fs.append(xf)
                ps.append(xp)
            fs = np.array(fs, float)
            ps = np.array(ps, float)
            rf = float((fs ** 2).mean() / fs.mean() ** 2) if fs.mean() > 0 else None
            rp = float((ps ** 2).mean() / ps.mean() ** 2) if ps.mean() > 0 else None
            row = {"n": n, "k": k, "kappa": k / n, "kappa_minus_kq": k / n - kq,
                   "E_Xf": float(fs.mean()), "E_Xp": float(ps.mean()),
                   "ratio_f": rf, "ratio_pf": rp,
                   "pigeonhole_2k_minus_1_over_n": 2 * (k / n) - 1,
                   "kappa_sq_baseline": (k / n) ** 2,
                   "R807A_collapse_ok": (None if (rf is None or rp is None)
                                         else abs(rf - rp) < 0.25)}
            rep["rows"].append(row)
            print(json.dumps(row, ensure_ascii=False), flush=True)

    rep["verdict_scenario"] = (
        "ratio_pf 在 κ_q 邻域若有界 ⟹ 情景 (b)（稀有配对承载，θ_RS 幸存）的弱证据；"
        "若在 κ_q 之前即爆 ⟹ 方法失效位置下移（F2 型）。**本载体（n ≤ 24）不足以分辨窗口**，"
        "结论只能作方向性读数，不作情景判决。")
    rep["ok"] = True
    p_out = out("finiten", f"verify_m2window_d{d}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("->", p_out)


if __name__ == "__main__":
    main()

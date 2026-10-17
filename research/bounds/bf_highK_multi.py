# -*- coding: utf-8 -*-
"""R889: b(d) 高 K 精化（d=5 判定 δ(5) 符号 + d=11/12 首测，R883 清单①与 δ(d) 延拓）.

R883 清单①：现状 b(5) = 0.37844（K ≤ 1800，外推误差 ~3e-5）与 δ(5) = −6.6e-5±3e-5
同量级 ⟹ 把 b(5) 推到 K ≤ 6000（误差 <1e-5）即可判定 δ(5) 符号——δ(5) = 0⁻ 或 0⁺
直接检验「d = 5 恰边际」vs「d = 5 已开启」（R882 统一结构的三角验证①）。
d = 11/12：δ(d) 热指纹律的延拓点（R860/A19 的 d=8 2σ 张力需要更多点分辨）。

用法: python research/bounds/bf_highK_multi.py --d 5
落盘: decycling_results/firstmoment/bf_highK_multi_d{d}.json
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out as out_path  # noqa: E402
from research.bounds.forest_vs_pf_threshold import alpha1, fit_inf  # noqa: E402

KS_BY_D = {5: (900, 1800, 3000, 4500, 6000), 11: (400, 600, 900, 1200),
           12: (400, 600, 900, 1200)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    args = ap.parse_args()
    d = args.d
    Ks = KS_BY_D[d]
    vals = []
    for K in Ks:
        a, _ = alpha1(d, K, True)
        v = 1 - a
        vals.append(v)
        print(f"d={d} K={K}: 1-alpha1={v:.7f}", flush=True)
    fit = fit_inf(Ks, vals)
    # 本脚本 vals = 1-α₁（b 值）；fit_inf 的 modelA/B 拟合的即 b(K) 序列，外推 = b(∞)
    b_inf_A = float(fit["modelA"])
    b_inf_B = float(fit["modelB"])
    b_inf = b_inf_A
    print(f"--> b({d}) = 1-alpha1(inf): modelA = {b_inf_A:.7f}  modelB = {b_inf_B:.7f}",
          flush=True)
    res = {"d": d, "Ks": list(Ks), "vals": vals, "b_inf": b_inf}
    p = out_path("firstmoment", f"bf_highK_multi_d{d}.json")
    Path(p).write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print("saved", p)


if __name__ == "__main__":
    main()

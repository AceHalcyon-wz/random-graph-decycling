"""R397-R399: 诱导伪森林一阶矩的"定向多重性"口径对照（退火率 vs Zhou 模型熵的关键口径变量）.

背景（R396 口径审计）:
  Zhou-2013 伪森林模型的配分函数
      Z(beta) = sum_{S} e^{-beta|S|} * N(G-S),
  其中 N(H) = H 的出度<=1 定向数 = prod_{树分量} |comp| * 2^{#单环分量}  (>=1).
  而既有机器 `pseudoforest_firstmoment.py` 计数的对象是
      X_alpha = #{S : |V\\S| = alpha n, G[V\\S] 伪森林}      (无多重性)
  其率函数 R(alpha) 与 popdyn 的 RS 熵 s_Bethe(e) 被直接对照（R370/R380），
  但两者口径不同：s_Bethe 含定向多重性，R 不含。

  本项目此前把两者 0.009 级的差异归因为"凝聚修正的连续形变"（R380）。
  本脚本做**口径决定性实验**：把多重性补进 EGF（树分量 x m、单环分量 x 2），
  得 R_mult(alpha) 与阈值 alpha_1^{mult}，与无多重性的 R / alpha_1 及
  theta_RS(d) 三方对照，判定差异是口径造成的还是物理（1RSB/凝聚）造成的。

判据（三分支）:
  A. 若 1 - alpha_1^{mult} ≈ theta_RS(d) 而 1 - alpha_1 偏离 ⟹ 差异 = 口径（多重性）；
  B. 若两者同偏离 theta_RS ⟹ 多重性指数在临界点为 o(n)（分量宏观化），
     差异为物理（退火 = 1RSB m=1 vs RS 的凝聚修正）；
  C. 若 1 - alpha_1^{mult} 偏离更大 ⟹ 多重性在临界点为指数级，s_Bethe 对照须改用 R_mult。

实现: 复用 `pseudoforest_firstmoment` 的 EGF 机器（build_tables / npf_log_table /
fm_rate / threshold），仅把分量 EGF 系数移位（monkeypatch 方式，不改动原机器）。
"""
from __future__ import annotations

import argparse
import json
import sys
from math import log
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from decycling.paths import out as result_path

import research.bounds.pseudoforest_firstmoment as pf

NEG = -np.inf
LOG2 = log(2.0)

MULT = {"on": False}
_ORIG_BUILD = pf.build_tables


def _patched_build(d, K, forest_only=False):
    t, u = _ORIG_BUILD(d, K, forest_only)
    if not MULT["on"]:
        return t, u
    m = np.arange(K + 1)
    # 树分量大小 m 有 m 个合法定向（选根）；单环分量有 2 个（环的两种绕向）
    lm = np.where(m >= 1, np.log(np.maximum(m, 1)), 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        t = t + lm
        u = u + LOG2
    return t, u


pf.build_tables = _patched_build


def table(d, K, mult, forest_only=False):
    MULT["on"] = mult
    try:
        return pf.npf_log_table(d, K, forest_only=forest_only)
    finally:
        MULT["on"] = False


# theta_RS(d) 权威表（R381/R371）：d=3..10
THETA_RS = {
    3: 0.25, 4: 1.0 / 3.0, 5: 0.37838, 6: 0.42360,
    7: 0.4613, 8: 0.49369, 9: 0.5223, 10: 0.54625,
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", type=int, default=120)
    ap.add_argument("--dmin", type=int, default=3)
    ap.add_argument("--dmax", type=int, default=8)
    ap.add_argument("--alphas", type=str, default="")
    args = ap.parse_args()
    K = args.K

    res = {"meta": {"K": K, "note": "R_mult: 树分量 x m、单环分量 x 2 的定向多重性口径"},
           "table": {}}
    for d in range(args.dmin, args.dmax + 1):
        N0 = table(d, K, mult=False)
        N1 = table(d, K, mult=True)
        k = K
        a1_0 = pf.threshold(d, N0, k)
        a1_1 = pf.threshold(d, N1, k)
        trs = THETA_RS.get(d)
        row = {
            "alpha1_nomult": round(float(a1_0), 6),
            "alpha1_mult": round(float(a1_1), 6),
            "bound_nomult": round(1.0 - float(a1_0), 6),
            "bound_mult": round(1.0 - float(a1_1), 6),
            "theta_RS": trs,
            "edge_bound": round(d / (2.0 * (d - 1.0)), 6),
        }
        if trs is not None:
            row["dev_nomult"] = round(1.0 - float(a1_0) - trs, 6)
            row["dev_mult"] = round(1.0 - float(a1_1) - trs, 6)
        # 率函数对照：在 alpha = 1 - theta_RS 处与若干网格点
        grid = [round(x, 3) for x in np.linspace(0.30, 0.80, 11)]
        if trs is not None:
            grid = sorted(set(grid + [round(1.0 - trs, 4)]))
        row["rate"] = []
        for a in grid:
            r0 = pf.fm_rate(a, d, N0, k)
            r1 = pf.fm_rate(a, d, N1, k)
            row["rate"].append({
                "alpha": a,
                "R_nomult": None if not np.isfinite(r0) else round(float(r0), 6),
                "R_mult": None if not np.isfinite(r1) else round(float(r1), 6),
                "mult_gap": (None if (not np.isfinite(r0) or not np.isfinite(r1))
                             else round(float(r1 - r0), 6)),
            })
        res["table"][str(d)] = row
        print(f"d={d}: 1-a1_nomult={row['bound_nomult']:.5f}  1-a1_mult={row['bound_mult']:.5f}"
              f"  theta_RS={trs}  dev_nomult={row.get('dev_nomult')}  dev_mult={row.get('dev_mult')}")

    path = result_path("firstmoment", "pf_multiplicity_rate.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print("saved:", path)


if __name__ == "__main__":
    main()

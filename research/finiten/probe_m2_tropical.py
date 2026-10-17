# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-6b（R939② 的零温锚）：M2 零温（min-sum）相干模乘子 I_scalar(inf)。

背景（R939②/R895-B）：M2 侧影响矩阵在 δ-塌缩下退化为标量 I_scalar，(d−1)χ_v = (d−3)²/(d−1)
  ⟹ 零温锚：I_scalar(∞) = (d−3)²/(d−1) = {1 (d=5), 9/5 (d=6), 25/6 (d=7)}；d=5 恰 1 ⟹ 边际。

为何不用有限 β 的 FD 探针（本任务的前身 probe_m2_chi.py 已证）：β ≳ 30 时不动点 q0*~e^{-cβ}
  撞浮点地板 ⟹ 中心差商失效（I_scalar 假爆至 1e7）——**正是 D-19 记载的现象**。

本方法（无 FD、无下溢、分段线性精确）：
  用本项目 `cavity.ms_update` 的口径（D-16 对齐）写 min-sum 更新 F；在正则塌缩不动点 (γ*,ρ*) 处，
  对"全部 d−1 条输入相干扰动"做**精确分段线性差分**（ε 双档互校，量级 O(1)），得 2×2 响应矩阵 D，
  相干模乘子 I_scalar = ρ(D)（(d−1) 分支因子已含在 D 内）。
用法: python research/finiten/probe_m2_tropical.py [d] [tag]
输出：decycling_results/finiten/probe_m2_tropical_d<d>.json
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


def ms_map(g, r):
    """min-sum 更新（与 cavity.ms_update 同式）：输入 (γ_k,ρ_k) 数组 → 输出标量 (γ',ρ')。"""
    m = np.minimum(g, r)
    M = float(m.sum())
    mm = np.where(g > 0.0, m, -1.0)
    mstar = max(float(mm.max()) if mm.size else 0.0, 0.0)
    W = min(1.0, M, M - mstar)
    W = max(W, 0.0)
    return 1.0 - W, M - W


def fixed_point(d, iters=100000, tol=1e-14, damp=0.5):
    g, r = 1.0, 1.0
    for _ in range(iters):
        n_g, n_r = ms_map(np.full(d - 1, g), np.full(d - 1, r))
        if max(abs(n_g - g), abs(n_r - r)) < tol:
            return n_g, n_r, True
        g, r = damp * n_g + (1 - damp) * g, damp * n_r + (1 - damp) * r
    return g, r, False


def coherent_matrix(d, gs, rs, eps):
    """相干扰动（全部 d−1 条输入同向同量）下的精确响应矩阵 D。"""
    base_g = np.full(d - 1, gs)
    base_r = np.full(d - 1, rs)
    f0 = np.array(ms_map(base_g, base_r))
    D = np.zeros((2, 2))
    for idx, (dg, dr) in enumerate([(eps, 0.0), (0.0, eps)]):
        out = np.array(ms_map(base_g + dg, base_r + dr))
        D[:, idx] = (out - f0) / eps
    return D


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tag = sys.argv[2] if len(sys.argv) > 2 else f"d{d}"
    anchor = (d - 3) ** 2 / (d - 1)
    gs, rs, conv = fixed_point(d)
    res = {"task": "NUM-6b", "d": d, "anchor_I_scalar_inf": anchor,
           "fixed_point_converged": bool(conv), "gamma_star": gs, "rho_star": rs}
    rows = []
    for eps in (1e-6, 1e-8, 1e-10):
        D = coherent_matrix(d, gs, rs, eps)
        ev = np.linalg.eigvals(D)
        res[f"D_eps{eps:.0e}"] = [[float(x) for x in row] for row in D]
        rows.append({"eps": eps, "I_scalar": float(np.max(np.abs(ev))),
                     "eigs": [str(complex(x)) for x in ev],
                     "trace": float(np.trace(D)), "det": float(np.linalg.det(D))})
        print(json.dumps(rows[-1]), flush=True)
    I = np.mean([r["I_scalar"] for r in rows])
    res["rows"] = rows
    res["I_scalar_mean"] = float(I)
    res["rel_err_vs_anchor"] = float((I - anchor) / anchor)
    res["verdict_anchor"] = ("命中（|rel err| < 2%）" if abs((I - anchor) / anchor) < 0.02
                             else "偏离锚点")
    p_out = out("finiten", f"probe_m2_tropical_{tag}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 50)
    print(json.dumps({k: res[k] for k in ("d", "gamma_star", "rho_star", "I_scalar_mean",
                                          "anchor_I_scalar_inf", "rel_err_vs_anchor",
                                          "verdict_anchor", "fixed_point_converged")},
                     ensure_ascii=False, indent=1))
    print("->", p_out)


if __name__ == "__main__":
    main()

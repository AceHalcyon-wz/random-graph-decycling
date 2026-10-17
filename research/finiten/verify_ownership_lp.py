# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-9：ownership-LP 间隙（R1006 预注册判据）。

LP（由 R1001 的匹配表述导出；$x$ 整时与 $E_0$ 逐字等价）：
    max  Σ_v x_v
    s.t. y_{e,u} + y_{e,v} ≥ x_u + x_v − 1        （乘积线性化：两端都保留 ⟹ 该边必须被"拥有"）
         y_{e,v} ≤ x_v                            （容量：未被保留者不能拥有）
         Σ_{e ∋ v} y_{e,v} ≤ x_v                  （每顶点至多拥有 1 条）
         0 ≤ x ≤ 1, 0 ≤ y ≤ 1
判据（R1006 预注册三分支）：
    ① (n − LP*)/n − θ_RS(c) = o(1)  ⟹ (U)+(L) 同时被多项式算法捕捉（转对偶分析）
    ② 间隙 Θ(n)                     ⟹ 记入 KILL LIST（第三族 LP 关闭）
    ③ 间隙 O(1)                     ⟹ 与 δ_algo 对表
对照：同图**精确** E₀（成对因子 ILP，`ilp_pf_decycling`）。
用法: python research/finiten/verify_ownership_lp.py [c_csv] [n_csv] [seeds] [tag]
输出：decycling_results/finiten/verify_ownership_lp_<tag>.json
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402
from research.finiten.pf_relax_gap import ilp_pf_decycling  # noqa: E402

THETA_RS = {3.0: 0.13480, 4.0: 0.21289, 6.0: 0.33452}


def build_lp(n, edges):
    """返回 (c_obj, A_ub, b_ub) 与变量布局：x = 0..n-1；y for (edge i, endpoint) = n+2i, n+2i+1。"""
    m = len(edges)
    nvar = n + 2 * m
    rows, cols, vals, rhs = [], [], [], []
    ri = 0

    def add(row_pairs, b):
        nonlocal ri
        for (c, v) in row_pairs:
            rows.append(ri)
            cols.append(c)
            vals.append(v)
        rhs.append(b)
        ri += 1

    for i, (u, v) in enumerate(edges):
        yu, yv = n + 2 * i, n + 2 * i + 1
        # y-sum ≥ x_u + x_v − 1  ⟺  x_u + x_v − y-sum ≤ 1   （R1006 的乘积线性化；符号经 K4 冒烟测试钉死）
        add([(u, 1.0), (v, 1.0), (yu, -1.0), (yv, -1.0)], 1.0)
        add([(yv, 1.0), (v, -1.0)], 0.0)                          # y_{e,v} ≤ x_v
        add([(yu, 1.0), (u, -1.0)], 0.0)                          # y_{e,u} ≤ x_u
    col_y = {}
    for i, (u, v) in enumerate(edges):
        col_y.setdefault(u, []).append(n + 2 * i)
        col_y.setdefault(v, []).append(n + 2 * i + 1)
    for v, cols_v in col_y.items():
        add([(c, 1.0) for c in cols_v] + [(v, -1.0)], 0.0)         # Σ y_{e,v} ≤ x_v
    A = coo_matrix((vals, (rows, cols)), shape=(ri, nvar)).tocsr()
    c_obj = np.zeros(nvar)
    c_obj[:n] = -1.0
    bounds = [(0.0, 1.0)] * nvar
    return c_obj, A, np.array(rhs), bounds


def main():
    cs = [float(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else "3,4,6")]
    ns = [int(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else "20,30,40")]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    tag = sys.argv[4] if len(sys.argv) > 4 else "er"
    rows = []
    for c in cs:
        for n in ns:
            for s in range(seeds):
                rng = np.random.default_rng(606 + 13 * n + 7 * int(c) + s)
                u, v = sample_er_edges(n, c, rng)
                edges = list(dict.fromkeys([tuple(sorted((int(a), int(b))))
                                            for a, b in zip(u.tolist(), v.tolist())]))
                t0 = time.time()
                c_obj, A, b, bounds = build_lp(n, edges)
                res = linprog(c_obj, A_ub=A, b_ub=b, bounds=bounds, method="highs")
                lp_val = -res.fun if res.success else None
                E0 = None
                if n <= 80:                       # ILP 上限（D-68）；大 n 只测 LP 密度
                    try:
                        E0 = ilp_pf_decycling(n, edges, time_limit=60.0)
                    except Exception:  # noqa: BLE001
                        E0 = None
                row = {"c": c, "n": n, "seed": s, "m": len(edges),
                       "lp_ok": bool(res.success), "LP_star": lp_val,
                       "n_minus_LP": (n - lp_val) if lp_val is not None else None,
                       "E0_exact": E0,
                       "lp_gap_density": ((n - lp_val) / n - THETA_RS.get(c, np.nan))
                       if lp_val is not None else None,
                       "integral_equals_lp": (E0 is not None and lp_val is not None
                                              and abs((n - lp_val) - E0) < 1e-9),
                       "theta_RS": THETA_RS.get(c),
                       "secs": round(time.time() - t0, 2)}
                rows.append(row)
                print(json.dumps(row, ensure_ascii=False), flush=True)
    dist = []
    for c in cs:
        for n in ns:
            sel = [r for r in rows if r["c"] == c and r["n"] == n and r["lp_ok"]]
            if not sel:
                continue
            gd = np.array([r["lp_gap_density"] for r in sel])
            dist.append({"c": c, "n": n, "seeds": len(sel),
                         "gap_density_mean": float(gd.mean()),
                         "gap_density_min": float(gd.min()),
                         "gap_density_max": float(gd.max()),
                         "n_times_gap_mean": float(gd.mean() * n),
                         "integral_equals_lp_frac": float(np.mean([r["integral_equals_lp"]
                                                                   for r in sel]))})
    rep = {"task": "NUM-9", "conjecture_ref": "R1006 预注册", "rows": rows,
           "per_scale": dist,
           "verdict_hint": ("间隙 < 0.01 密度（接近 o(n)）⟹ 走对偶分析（分支①）"
                            if dist and max(d["gap_density_mean"] for d in dist) < 0.01
                            else "间隙显著 ⟹ 按 R1006 分支②/③ 判读")}
    p_out = out("finiten", f"verify_ownership_lp_{tag}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 50)
    print(json.dumps(rep["verdict_hint"], ensure_ascii=True))
    for d in dist:
        print(json.dumps(d, ensure_ascii=True))
    print("->", p_out)


if __name__ == "__main__":
    main()

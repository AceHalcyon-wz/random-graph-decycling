# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-11：ownership-LP 的**对偶解结构**（R1012 的预测检验）。

R1012 的预测（由全 LP 原始解的互补松弛推出）：原始最优 ≈ 度阈值规则（c=3 处 80% 取 0/1、
x 随度单调降）⟹ **对偶最优的支撑应落在"阈值度类"的顶点与其关联边**上。
本任务：用 `linprog` 的 marginals 提取对偶解，报告
  ① 对偶目标（应 = LP*）、② 各类约束上的非零对偶计数、③ 逐度类的对偶均值（检验"支撑在阈值度类"）、
  ④ 对偶可行性（A^T y ≥ c 的违反量）。
用法: python research/finiten/verify_ownership_dual.py [c_csv] [ns_csv] [seeds]
输出：decycling_results/finiten/verify_ownership_dual.json
"""
from __future__ import annotations

import json
import os
import sys
import collections

import numpy as np
from scipy.optimize import linprog

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges, sample_regular_edges_swap  # noqa: E402
from research.finiten.verify_ownership_lp import build_lp  # noqa: E402

THETA_RS = {3.0: 0.13480, 4.0: 0.21289, 6.0: 0.33452}


def main():
    kind = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1][0].isdigit() else "er"
    cs = [float(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else "3,4")]
    ns = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else "100,200")]
    seeds = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    rows = []
    for c in cs:
        for n in ns:
            for s in range(seeds):
                rng = np.random.default_rng(313 + 17 * n + int(c) + s)
                if kind == "er":
                    u, v = sample_er_edges(n, c, rng)
                else:
                    u, v = sample_regular_edges_swap(n, int(c), rng)
                edges = list(dict.fromkeys([tuple(sorted((int(a), int(b))))
                                            for a, b in zip(u.tolist(), v.tolist())]))
                deg = np.zeros(n, dtype=int)
                for (a, b) in edges:
                    deg[a] += 1
                    deg[b] += 1
                cobj, A, b, bounds = build_lp(n, edges)
                res = linprog(cobj, A_ub=A, b_ub=b, bounds=bounds, method="highs")
                if not res.success:
                    rows.append({"c": c, "n": n, "seed": s, "ok": False})
                    continue
                y = res.ineqlin.marginals           # ≥ 0（对偶）
                lp = -res.fun
                # 逐度类对偶均值（约束行按类型：0..m-1 = 边的乘积行；m..3m-1 = y≤x 行；其后 = 逐顶点行）
                m = len(edges)
                n_edge_rows = m
                n_yx_rows = 2 * m
                vert_rows = y[n_edge_rows + n_yx_rows:]
                bydeg = collections.defaultdict(list)
                for vtx in range(n):
                    if vtx < len(vert_rows):
                        bydeg[int(deg[vtx])].append(float(vert_rows[vtx]))
                # 对偶可行性检查：A^T y + (bounds duals) ≥ c
                lbm = res.lower.marginals if hasattr(res, "lower") else None
                aty = A.T.dot(y)
                if lbm is not None:
                    aty = aty - np.asarray(lbm)
                viol = float(np.max(cobj - aty))
                row = {"kind": kind, "c": c, "n": n, "seed": s, "ok": True,
                       "LP_star": lp, "n_minus_LP": n - lp,
                       "dens": (n - lp) / n, "theta_RS": THETA_RS.get(c),
                       "n_nonzero_edge_duals": int(np.sum(y[:n_edge_rows] > 1e-9)),
                       "n_nonzero_yx_duals": int(np.sum(y[n_edge_rows:n_edge_rows + n_yx_rows] > 1e-9)),
                       "n_nonzero_vert_duals": int(np.sum(vert_rows > 1e-9)),
                       "dual_mean_by_deg": {str(d): float(np.mean(bydeg[d]))
                                            for d in sorted(bydeg)[:10]},
                       "n_by_deg": {str(d): len(bydeg[d]) for d in sorted(bydeg)[:10]},
                       "dual_primal_violation": viol}
                rows.append(row)
                print(json.dumps(row, ensure_ascii=False, default=str)[:700], flush=True)
    rep = {"task": "NUM-11", "kind": kind, "rows": rows}
    p_out = out("finiten", f"verify_ownership_dual_{kind}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("->", p_out)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-13：对偶最优解的**局部依赖结构**（R1022 的下一步）。

问题：ownership-LP 的最优对偶是否只依赖**少数局部计数**（如自身度 + 低度邻居数）？
若是，则可写出**显式局部证书**（(U) 的执行形态）。
方法：解 LP → 取 marginals → 把逐顶点行对偶 γ_v 与上界对偶 w_v 按
      (d_v, n_leaf := #{u∈N(v): d_u≤1}, n_deg2 := #{u∈N(v): d_u=2}) 分格统计
      → 报格内均值与格间方差，并与"仅按度类"分格对照（解释力比较）。
用法: python research/finiten/verify_dual_local.py [c] [n] [seeds]
输出：decycling_results/finiten/verify_dual_local.json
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
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402
from research.finiten.verify_ownership_lp import build_lp  # noqa: E402


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    rows = []
    for s in range(seeds):
        rng = np.random.default_rng(515 + 23 * n + s)
        u, v = sample_er_edges(n, c, rng)
        edges = list(dict.fromkeys([tuple(sorted((int(a), int(b))))
                                    for a, b in zip(u.tolist(), v.tolist())]))
        deg = np.zeros(n, dtype=int)
        adj = [[] for _ in range(n)]
        for (a, b) in edges:
            deg[a] += 1
            deg[b] += 1
            adj[a].append(b)
            adj[b].append(a)
        cobj, A, b, bounds = build_lp(n, edges)
        res = linprog(cobj, A_ub=A, b_ub=b, bounds=bounds, method="highs")
        if not res.success:
            continue
        m = len(edges)
        lam = np.asarray(res.ineqlin.marginals)
        up = np.asarray(res.upper.marginals)
        vrows = lam[m + 2 * m:]                     # 逐顶点行对偶（负值约定）
        # build_lp 只对"有边的顶点"逐行生成（升序）⟹ 须按该次序回填
        vlist = [i for i in range(n) if deg[i] > 0]
        gam = np.zeros(n)                           # 孤立顶点：γ=0（其约束退化）
        w = np.ones(n)                              # 孤立顶点：w=1（免费保留）
        for idx, vtx in enumerate(vlist):
            if idx < len(vrows):
                gam[vtx] = -float(vrows[idx])
        for vtx in range(n):
            w[vtx] = -float(up[vtx]) if vtx < len(up) else 0.0
        w = np.maximum(w, 0.0)
        # 局部计数
        nleaf = np.array([sum(1 for x in adj[i] if deg[x] <= 1) for i in range(n)])
        ndeg2 = np.array([sum(1 for x in adj[i] if deg[x] == 2) for i in range(n)])
        # 分格
        def cell_stats(vals, keys):
            d = collections.defaultdict(list)
            for i in range(n):
                d[keys[i]].append(float(vals[i]))
            return {str(k): (float(np.mean(x)), len(x)) for k, x in sorted(d.items())}

        keyA = [(int(deg[i]),) for i in range(n)]                       # 仅度类
        keyB = [(int(deg[i]), int(nleaf[i])) for i in range(n)]         # 度 + 叶邻居数
        keyC = [(int(deg[i]), int(nleaf[i]), int(ndeg2[i])) for i in range(n)]
        # 解释力：格间/总方差比
        def r2(vals, key):
            tot = float(np.var(vals)) * len(vals)
            grp = collections.defaultdict(list)
            for i in range(len(vals)):
                grp[key[i]].append(float(vals[i]))
            wit = sum(len(x) * float(np.var(x)) for x in grp.values())
            return 1.0 - wit / max(tot, 1e-30)
        row = {"c": c, "n": n, "seed": s, "ok": True,
               "gamma_by_deg": cell_stats(gam, keyA),
               "gamma_by_deg_nleaf": cell_stats(gam, keyB),
               "W_by_deg_nleaf": cell_stats(w, keyB),
               "gamma_by_deg_nleaf_ndeg2": cell_stats(gam, keyC),
               "R2_gamma_deg": r2(gam, keyA), "R2_gamma_deg_nleaf": r2(gam, keyB),
               "R2_gamma_deg_nleaf_ndeg2": r2(gam, keyC),
               "R2_W_deg_nleaf": r2(w, keyB),
               "gamma_mean": float(gam.mean()), "W_mean": float(w.mean())}
        rows.append(row)
        print(json.dumps({k: row[k] for k in ("c", "n", "seed", "R2_gamma_deg",
                                              "R2_gamma_deg_nleaf",
                                              "R2_gamma_deg_nleaf_ndeg2",
                                              "R2_W_deg_nleaf", "gamma_mean",
                                              "W_mean")}, ensure_ascii=False,
                         default=str), flush=True)
    rep = {"task": "NUM-13", "rows": rows}
    p_out = out("finiten", "verify_dual_local.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 40)
    for r in rows:
        print(json.dumps({k: r[k] for k in ("R2_gamma_deg", "R2_gamma_deg_nleaf",
                                            "R2_gamma_deg_nleaf_ndeg2")},
                         ensure_ascii=False))
    print("->", p_out)


if __name__ == "__main__":
    main()

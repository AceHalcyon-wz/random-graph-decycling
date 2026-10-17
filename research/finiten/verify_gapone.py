# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-2：conj:gapone（gap = E₀ − θ_Bethe ≤ 1 于扩张器）的规模化检验。

权威文档：F13「gap 的分数结构与相消」——gap 分数顶点 Θ(n) 但 gap < 1（telescoping 相消）；
          conj:gapone（gap ≤ 1 于扩张器）= 最弱量化形态；L1 tropical 恒等式 gap ≤ C·min δ（C ≈ 0.4）。
方法：同图精确 E₀（成对因子 ILP）+ 多起点 loopy min-sum 的 θ_Bethe（取 min，下界安全方向），
      n 推到 32/40（既有落盘 min_sum_gap.json 只到 n = 28）。
输出：decycling_results/finiten/verify_gapone.json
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
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402
from research.finiten.bethe_upper_bound import loopy_minsum_bethe  # noqa: E402
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set  # noqa: E402


def one(n, c, seed, ms_seeds):
    rng = np.random.default_rng(5000 + n * 10 + seed)
    u, v = sample_er_edges(n, c, rng)
    adj = [[] for _ in range(n)]
    for a, b in zip(u.tolist(), v.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    E0 = optimal_deletion_set(n, edges)[0]
    ths = [loopy_minsum_bethe(adj, seed=sd, damp=0.5)[0] for sd in range(ms_seeds)]
    th = float(min(ths))
    return {"n": n, "c": c, "seed": seed, "m": len(edges), "E0": int(E0),
            "theta_Bethe_min": th, "gap": float(E0 - th),
            "theta_spread": float(max(ths) - min(ths)),
            "gap_le_1": bool(E0 - th <= 1.0 + 1e-12), "gap_over_n": float((E0 - th) / n)}


def main():
    c = 3.0
    plan = [(20, 6, 6), (24, 6, 6), (32, 6, 6), (40, 6, 8)]
    rows = []
    for (n, seeds, ms) in plan:
        for s in range(seeds):
            rec = one(n, c, s, ms)
            rows.append(rec)
            print(json.dumps(rec, ensure_ascii=False), flush=True)
    dist = []
    for (n, seeds, ms) in plan:
        sel = [r for r in rows if r["n"] == n]
        g = np.array([r["gap"] for r in sel])
        dist.append({"n": n, "seeds": len(sel),
                     "gap_min": float(g.min()), "gap_med": float(np.median(g)),
                     "gap_max": float(g.max()), "gap_mean": float(g.mean()),
                     "gap_over_n_mean": float(np.mean([r["gap_over_n"] for r in sel])),
                     "all_le_1": bool(all(r["gap_le_1"] for r in sel)),
                     "theta_spread_max": float(max(r["theta_spread"] for r in sel))})
    rep = {"task": "NUM-2", "conjecture": "conj:gapone (gap <= 1 on expanders)",
           "c": c, "rows": rows, "per_scale": dist,
           "verdict": ("gap ≤ 1 全部成立且不随 n 增长（支持 conj:gapone / gap=O(1)）"
                       if all(d["all_le_1"] for d in dist) else "存在 gap > 1 的点"),
           "ok": all(d["all_le_1"] for d in dist)}
    p_out = out("finiten", "verify_gapone.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1)
    print("=" * 60)
    print(json.dumps({"ok": rep["ok"], "verdict": rep["verdict"], "per_scale": dist,
                      "out": p_out}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()

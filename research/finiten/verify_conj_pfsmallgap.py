# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-1：conj:pfsmallgap（φ − E₀ = O(1)）与 R404-A 机制（φ ≤ E₀ + u）的 ILP 检验。

权威文档对象：
  conj:pfsmallgap   ER n = 60–200 已测 42 例（gap ≤ 2、不随 n 增长）；本任务把 n 推到 250/400，
                    reg(5) 推到 n = 80/120，逐规模点报**分布**（D-50 纪律：阶判别必须报分位数）。
  R404-A            E₀(G) = min|S|: G−S 伪森林；φ(G) = min|S|: G−S 森林；u = 最优伪森林解的单环分量数；
                    断言 φ ≤ E₀ + u（构造性见证），且 u = O(n/log n)。
  审查基线对比     算法缺口 δ_algo = 0.0060（锁定表）与 E₀/n 的精确 ILP 对照。

方法：scipy.optimize.milp（成对因子语义，E₀）+ MTZ（φ），逐点 try/except（D-52），2-核归一（D-28）。
输出：decycling_results/finiten/verify_pfsmallgap.json
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from research.finiten.pf_relax_gap import (  # noqa: E402
    er_graph, regular_graph, ilp_pf_decycling, ilp_forest_fvs,
    induced_structure, two_core,
)


def one_instance(n, c, seed, kind, tl):
    rng = np.random.default_rng(1000 * seed + n)
    if kind == "er":
        nv, edges = er_graph(n, c, rng)
    else:
        nv, edges = regular_graph(n, int(c), rng)
    rec = {"kind": kind, "n": n, "c": c, "seed": seed, "status": "ok"}
    try:
        t0 = time.time()
        E0, dele = ilp_pf_decycling(nv, edges, with_solution=True, time_limit=tl)
        phi = ilp_forest_fvs(nv, edges, time_limit=tl)
        keep = ~dele
        st = induced_structure(nv, edges, keep)
        nc, core_edges = two_core(nv, edges)
        rec.update({"E0": int(E0), "phi": int(phi), "gap": int(phi - E0),
                    "u": int(st["unicyclic"]), "ncomp": int(st["ncomp"]),
                    "nc_core": int(nc),
                    "rho_core": float(E0 / nc) if nc else None,
                    "phi_le_E0_plus_u": bool(phi <= E0 + st["unicyclic"]),
                    "E0_over_n": E0 / nv, "phi_over_n": phi / nv,
                    "secs": round(time.time() - t0, 2)})
    except Exception as exc:  # noqa: BLE001 —— D-52：单点失败不得吃掉全批
        rec["status"] = f"failed: {type(exc).__name__}: {exc}"
    return rec


def main():
    tl = 90.0
    plan = [("er", 3.0, 250, 3), ("er", 3.0, 400, 3), ("er", 4.0, 250, 3),
            ("er", 4.0, 400, 3), ("reg", 5.0, 80, 3), ("reg", 5.0, 120, 3)]
    rows = []
    for (kind, c, n, nseed) in plan:
        for s in range(nseed):
            rec = one_instance(n, c, s, kind, tl)
            rows.append(rec)
            print(json.dumps(rec, ensure_ascii=False), flush=True)

    # 逐规模点分布（D-50）
    dist = []
    for (kind, c, n, _ns) in plan:
        sel = [r for r in rows if r["kind"] == kind and r["c"] == c and r["n"] == n
               and r["status"] == "ok"]
        if not sel:
            dist.append({"kind": kind, "c": c, "n": n, "status": "no_ok_point"})
            continue
        gaps = np.array([r["gap"] for r in sel])
        us = np.array([r["u"] for r in sel])
        dist.append({"kind": kind, "c": c, "n": n, "n_ok": len(sel),
                     "gap_min": int(gaps.min()), "gap_med": float(np.median(gaps)),
                     "gap_max": int(gaps.max()),
                     "gap_mean": float(gaps.mean()),
                     "u_med": float(np.median(us)), "u_max": int(us.max()),
                     "E0_over_n_med": float(np.median([r["E0_over_n"] for r in sel])),
                     "rho_core_med": float(np.median([r["rho_core"] for r in sel
                                                      if r["rho_core"] is not None])),
                     "phi_le_E0_plus_u_all": bool(all(r["phi_le_E0_plus_u"] for r in sel))})
    rep = {"task": "NUM-1", "round": "A29-verify", "time_limit_s": tl,
           "rows": rows, "per_scale_distribution": dist,
           "failures": [r for r in rows if r["status"] != "ok"],
           "pfsmallgap_verdict": ("支持 O(1)（gap_max 不随 n 增长）"
                                 if all(d.get("gap_max", 0) <= 2 for d in dist)
                                 else "见分布（gap_max > 2）")}
    rep["ok"] = all(r["status"] == "ok" for r in rows) and \
        all(d.get("phi_le_E0_plus_u_all", True) for d in dist)
    p_out = out("finiten", "verify_pfsmallgap.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1)
    print("=" * 60, flush=True)
    print(json.dumps({"ok": rep["ok"], "verdict": rep["pfsmallgap_verdict"],
                      "dist": dist, "out": p_out}, ensure_ascii=False, indent=1), flush=True)


if __name__ == "__main__":
    main()

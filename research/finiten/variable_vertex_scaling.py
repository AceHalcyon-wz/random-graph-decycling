# -*- coding: utf-8 -*-
"""可变顶点数的标度（R74：判定 V(n)=o(n) 还是 Θ(n)，决定"无凝聚"的证明方向）。

R72/R73：最优解对称差 |S*ΔS*'| = o(n)，其支撑集 = 可变顶点（R68 的"可变"集）。
可变顶点数 V(n) 是"软选择"的总规模；若 V(n)=o(n) ⟹ 最优解数 M ≤ n^{V(n)} = e^{o(n)}
（子指数）⟹ 无凝聚；若 V(n)=Θ(n) ⟹ M 或指数、无凝聚结论须重审。

方法：对每顶点 v 解两个 ILP（Σd=E0 且 d_v=1 / d_v=0），区分强制删/强制留/可变。
O(2n) 次 ILP，可推到 n≈100（每图几分钟）。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges, build_csr, peel_core
from decycling.paths import out
from research.finiten.pseudoforest_multiplicity import (build_milp, _milp,
                                                        optimal_deletion_set)

__all__ = ["variable_structure", "scan", "run"]


def variable_structure(n, edges):
    A, lb, ub, nvar = build_milp(n, edges)
    E0, _ = optimal_deletion_set(n, edges)
    base = [([(i, 1.0) for i in range(n)], E0),
            ([(i, -1.0) for i in range(n)], -E0)]
    nvar_forced_del = 0
    nvar_forced_keep = 0
    nvar_variable = 0
    for v in range(n):
        r1 = _milp(A, lb, ub, nvar, base + [([(v, -1.0)], -1.0)], n)
        can_del = r1.success and abs(round(r1.fun) - E0) < 0.5
        r2 = _milp(A, lb, ub, nvar, base + [([(v, 1.0)], 0.0)], n)
        can_keep = r2.success and abs(round(r2.fun) - E0) < 0.5
        if can_del and not can_keep:
            nvar_forced_del += 1
        elif can_keep and not can_del:
            nvar_forced_keep += 1
        else:
            nvar_variable += 1
    return dict(E0=E0, forced_del=nvar_forced_del,
                forced_keep=nvar_forced_keep, variable=nvar_variable)


def scan(ns=(50, 60, 70, 80), c=3.0, seeds=2, seed0=0, verbose=True):
    rows = []
    for n in ns:
        for s in range(seeds):
            rng = np.random.default_rng(seed0 + int(c * 1000) + n * 100 + s)
            u, v = sample_er_edges(n, c, rng)
            edges = list(zip(u.tolist(), v.tolist()))
            start, nbr = build_csr(n, u, v)
            alive, _ = peel_core(start, nbr, np.ones(n, dtype=bool))
            nc = int(alive.sum())
            r = variable_structure(n, edges)
            r.update(n=n, seed=s, n_core=nc)
            rows.append(r)
            if verbose:
                print(f"n={n} seed={s} E0={r['E0']} core={nc} "
                      f"可变={r['variable']} 强制删={r['forced_del']} "
                      f"强制留={r['forced_keep']} (可变/n={r['variable']/n:.2f})",
                      flush=True)
    return rows


def run(ns=(50, 60, 70, 80), c=3.0, seeds=2, seed0=0, verbose=True):
    rows = scan(ns=ns, c=c, seeds=seeds, seed0=seed0, verbose=verbose)
    path = out("finiten", "variable_vertex_scaling.json")
    with open(path, "w") as f:
        json.dump(dict(c=c, ns=list(ns), seeds=seeds, rows=rows), f, indent=1)
    if verbose:
        print(f"落盘 {path}")
    return rows, path


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, nargs="+", default=[50, 60, 70, 80])
    ap.add_argument("--c", type=float, default=3.0)
    ap.add_argument("--seeds", type=int, default=2)
    args = ap.parse_args()
    run(ns=args.n, c=args.c, seeds=args.seeds, verbose=True)

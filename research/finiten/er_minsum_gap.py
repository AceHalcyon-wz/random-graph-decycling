"""R415：ER 2-核上的 min-sum 紧性 gap = E0 − θ_B 的更大 n 测量（F13 正向证据）。

机制：θ_B(G) ≤ E0(G) 无条件（Ruozzi–Tatikonda）；F13 猜 gap = O(1)（扩张型
ER 2-核无孤立纯环、伪码字核 O(1)）。手稿 n≤40 实测 gap/n→0.0025；本脚本把
该测量推到 n=150–400（E0 用精确 ILP，θ_B 用向量化 loopy min-sum 多种子取 min，
D-35 纪律）。

输出：decycling_results/finiten/er_minsum_gap.json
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

from decycling.paths import out                                     # noqa: E402
from research.finiten.pf_relax_gap import (                          # noqa: E402
    er_graph, two_core, ilp_pf_decycling)
from research.finiten.loopy_vectorized import LoopyStructure, loopy_vec  # noqa: E402


def theta_b(adj, seeds=12, damp=0.5, iters=40000, tol=1e-12):
    struct = LoopyStructure(adj)
    best = np.inf
    nconv = 0
    for s in range(seeds):
        tb, diff, niter, _, _ = loopy_vec(struct, seed=1000 + s, damp=damp,
                                          iters=iters, tol=tol)
        if diff < 1e-8:
            best = min(best, tb)
            nconv += 1
    return (best if nconv > 0 else None), nconv


def run(c=3.0, ns=(150, 250, 400), ninst=5, seeds=12, tl=300.0, verbose=True):
    rows = []
    for n in ns:
        for inst in range(ninst):
            rng = np.random.default_rng(7000 + n + inst)
            nn, edges = er_graph(n, c, rng)
            nc, sub = two_core(nn, edges)
            adj = [[] for _ in range(nc)]
            for u, v in sub:
                adj[u].append(v)
                adj[v].append(u)
            E0 = ilp_pf_decycling(nc, sub, time_limit=tl)
            tb, nconv = theta_b(adj, seeds=seeds)
            gap = (E0 - tb) if tb is not None else None
            rows.append(dict(c=c, n=nn, n_core=nc, inst=inst,
                             E0=E0, thetaB=tb, gap=gap, n_conv=nconv))
            if verbose:
                print(f"  c={c} n={n} (core {nc}) inst={inst}: E0={E0} "
                      f"thetaB={tb if tb is not None else 'NC'} "
                      f"gap={gap if gap is not None else 'NC'} "
                      f"conv={nconv}/{seeds}", flush=True)
    path = out("finiten", "er_minsum_gap.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1, ensure_ascii=False)
    # 汇总
    print("\n汇总 gap/n（仅收敛实例）:")
    for n in ns:
        g = np.array([r["gap"] for r in rows if r["n"] == n and r["gap"] is not None])
        if len(g):
            print(f"  n={n}: gap = {g.mean():.3f} ± {g.std(ddof=1):.3f}, "
                  f"gap/n = {g.mean()/n:.4f}  (n={len(g)})")
    return rows, path


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, nargs="+", default=[150, 250, 400])
    ap.add_argument("--ninst", type=int, default=5)
    ap.add_argument("--seeds", type=int, default=12)
    a = ap.parse_args()
    run(ns=tuple(a.n), ninst=a.ninst, seeds=a.seeds)

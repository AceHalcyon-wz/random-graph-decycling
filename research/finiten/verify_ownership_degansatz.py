# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-10：ownership-LP 的**度类 ansatz**（可证界的显式化）+ 解结构提取。

动机（R1010 的执行结论）：(U) 在 c ≤ 5.4 等价于"构造 ownership-LP 的对偶/原始证书"。
本任务把候选证书限制在**只依赖度**的族里（与定理 G 的度剖面机器同族），并比较三者的值：
    LP*（全 LP，上界最小）
  ≥ LP_deg（度类 ansatz：x_v = x_δ、y 只依端点度类；**这对 (U) 是可证形态**，且是有限维凸优化）
  ≥ ?   与 (1 − θ_RS)·n 比较
若 LP_deg ≈ LP* ≈ (1−θ_RS)n ⟹ **(U) 存在"仅度剖面"的显式证书**（可解析化）。
同时报解结构：E[x|δ]、x 取 0/1 的比例、y 分布。
用法: python research/finiten/verify_ownership_degansatz.py [kind] [params] [ns] [seeds]
      kind = er / reg
输出：decycling_results/finiten/verify_ownership_degansatz_<kind>.json
"""
from __future__ import annotations

import json
import os
import sys
import time
import collections

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges, sample_regular_edges_swap  # noqa: E402
from research.finiten.verify_ownership_lp import build_lp  # noqa: E402

THETA_RS = {3.0: 0.13480, 4.0: 0.21289, 6.0: 0.33452, 10.0: 0.48370}


def degree_class_lp(n, edges, deg):
    """度类 ansatz LP。

    变量：x_δ（度 δ 顶点的保留分数，δ ∈ D）、w[δ,δ']（度 δ 端点"拥有"一条 (δ,δ') 边的量）。
    约束：w[δ,δ'] + w[δ',δ] ≥ x_δ + x_{δ'} − 1；w[δ,δ'] ≤ x_δ；
          对每个度 δ 顶点：Σ_{δ'} m(δ,δ')·w[δ,δ'] ≤ x_δ   （m(δ,δ') = 该顶点连到度 δ' 的邻居数期望——
          这里用**每顶点平均**：deg-类内所有顶点的该量和 / n_δ）
    目标：max Σ_δ n_δ x_δ / n。
    """
    D = sorted(set(int(d) for d in deg))
    idx = {d: i for i, d in enumerate(D)}
    k = len(D)
    pairs = sorted({(min(a, b), max(a, b)) for (a, b) in
                    [(int(deg[u]), int(deg[v])) for (u, v) in edges]})
    pid = {p: i for i, p in enumerate(pairs)}
    nvar = k + 2 * len(pairs)          # x_δ；w[δ,δ'] 与 w[δ',δ]
    rows, cols, vals, rhs = [], [], [], []
    ri = 0

    def add(pairs_v, b):
        nonlocal ri
        for (c, v) in pairs_v:
            rows.append(ri)
            cols.append(c)
            vals.append(v)
        rhs.append(b)
        ri += 1

    def wid(a, b):
        p = (min(a, b), max(a, b))
        j = pid[p]
        return k + 2 * j if a <= b else k + 2 * j + 1

    for (a, b) in pairs:
        ia, ib = idx[a], idx[b]
        add([(ia, 1.0), (ib, 1.0), (wid(a, b), -1.0), (wid(b, a), -1.0)], 1.0)  # w-s ≥ x_a+x_b−1
        add([(wid(a, b), 1.0), (ia, -1.0)], 0.0)
        add([(wid(b, a), 1.0), (ib, -1.0)], 0.0)
    # 每顶点容量（**精确逐顶点**；用度类平均会失去"真限制"性质，出现"弱限制更强值"的假象）
    nb_profile = collections.defaultdict(lambda: collections.Counter())
    cnt = collections.Counter(int(d) for d in deg)
    for (u, v) in edges:
        nb_profile[int(u)][int(deg[v])] += 1
        nb_profile[int(v)][int(deg[u])] += 1
    for vtx in range(n):
        d = int(deg[vtx])
        row = [(idx[d], -1.0)]
        for d2, cnv in nb_profile[vtx].items():
            row.append((wid(d, int(d2)), float(cnv)))
        if len(row) > 1:
            add(row, 0.0)
    A = coo_matrix((vals, (rows, cols)), shape=(ri, nvar)).tocsr()
    cobj = np.zeros(nvar)
    for d in D:
        cobj[idx[d]] = -cnt[d] / n
    res = linprog(cobj, A_ub=A, b_ub=np.array(rhs), bounds=[(0.0, 1.0)] * nvar,
                  method="highs")
    return (-res.fun if res.success else None), D, res.x[:k] if res.success else None


def main():
    kind = sys.argv[1] if len(sys.argv) > 1 else "er"
    params = [float(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else "3,4")]
    ns = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else "200,400")]
    seeds = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    rows = []
    for p in params:
        for n in ns:
            for s in range(seeds):
                rng = np.random.default_rng(909 + 11 * n + int(p) + s)
                if kind == "er":
                    u, v = sample_er_edges(n, p, rng)
                else:
                    u, v = sample_regular_edges_swap(n, int(p), rng)
                edges = list(dict.fromkeys([tuple(sorted((int(a), int(b))))
                                            for a, b in zip(u.tolist(), v.tolist())]))
                deg = np.zeros(n, dtype=int)
                for (a, b) in edges:
                    deg[a] += 1
                    deg[b] += 1
                t0 = time.time()
                cobj, A, b, bounds = build_lp(n, edges)
                res = linprog(cobj, A_ub=A, b_ub=b, bounds=bounds, method="highs")
                lp_full = -res.fun if res.success else None
                x = res.x[:n] if res.success else None
                lp_deg, D, xs = degree_class_lp(n, edges, deg)
                # 解结构
                struct = None
                if x is not None:
                    x01 = float(np.mean((x < 1e-6) | (x > 1 - 1e-6)))
                    bydeg = collections.defaultdict(list)
                    for i in range(n):
                        bydeg[int(deg[i])].append(float(x[i]))
                    struct = {"frac_x_in_01": x01,
                              "mean_x_by_deg": {str(d): float(np.mean(bydeg[d]))
                                                for d in sorted(bydeg)[:12]},
                              "n_by_deg": {str(d): len(bydeg[d])
                                           for d in sorted(bydeg)[:12]}}
                row = {"kind": kind, "param": p, "n": n, "seed": s, "m": len(edges),
                       "LP_full_dens": (None if lp_full is None else (n - lp_full) / n),
                       "LP_deg_dens": (None if lp_deg is None else (n - lp_deg * n) / n),
                       "theta_RS": THETA_RS.get(p),
                       "gap_deg_vs_full": (None if (lp_deg is None or lp_full is None)
                                           else (lp_full - lp_deg * n) / n),
                       "deg_x_by_class": (None if xs is None else
                                          [float(z) for z in xs]),
                       "D": D, "struct": struct,
                       "secs": round(time.time() - t0, 2)}
                rows.append(row)
                print(json.dumps(row, ensure_ascii=False, default=str)[:600], flush=True)
    rep = {"task": "NUM-10", "kind": kind, "rows": rows}
    p_out = out("finiten", f"verify_ownership_degansatz_{kind}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    # 汇总裁剪
    agg = collections.defaultdict(lambda: {"full": [], "deg": []})
    for r in rows:
        kk = (r["param"], r["n"])
        if r["LP_full_dens"] is not None:
            agg[kk]["full"].append(r["LP_full_dens"])
        if r["LP_deg_dens"] is not None:
            agg[kk]["deg"].append(r["LP_deg_dens"])
    for kk in sorted(agg):
        f = agg[kk]["full"]
        dg = agg[kk]["deg"]
        print("param=%s n=%d  LP_full=%.5f  LP_deg=%.5f  theta=%.5f" %
              (kk[0], kk[1], float(np.mean(f)), float(np.mean(dg)),
               THETA_RS.get(kk[0], float("nan"))), flush=True)
    print("->", p_out)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R816: F17 生死判决——尘交换类（交换图连通分量）的类级计数.

理论（R814/R815）：ER 解空间的尘交换规范自由度 ⟹ 对级膨胀；类（交换图
连通分量）= 规范等价类。类级计数 X_class = #分量：
  - 若 s_dust(κ) := (1/n)ln(X/X_class) 与退火-淬火缺口吻合，且类级计数
    在 κ = 1−θ_RS 处率归零（凝聚点），则 F17 通向淬火一阶矩 = 下半 P1a；
  - 若类体积 e^{Θ(n)} 不均匀 ⟹ 类级二阶矩可行性另判。

方法：固定图上枚举 |A|=k 伪森林解；交换边 = 单顶点交换（|AΔB|=2 且
同为解）；并查集求分量；报告 X、X_class、类体积分布、(X, X_class) 的
跨图二阶矩比。

用法: python research/finiten/dust_class_count.py [--n 16] [--k 10] [--c 3.0]
      [--graphs 300]
落盘: decycling_results/finiten/dust_class_count.json
"""
import argparse
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling.paths import out as _out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402


def pforest_components(adj_sets, S, n):
    """返回 (是否伪森林, comp_of dict, 分量数)。"""
    inset = bytearray(n)
    for s in S:
        inset[s] = 1
    seen = bytearray(n)
    comp_of = {}
    comps = []
    for s in S:
        if seen[s]:
            continue
        stack = [s]
        seen[s] = 1
        ci = len(comps)
        comp = []
        while stack:
            x = stack.pop()
            comp_of[x] = ci
            comp.append(x)
            for b in adj_sets[x]:
                if inset[b] and not seen[b]:
                    seen[b] = 1
                    stack.append(b)
        comps.append(comp)
    comp_e = [0] * len(comps)
    for x in S:
        for b in adj_sets[x]:
            if inset[b]:
                comp_e[comp_of[x]] += 1
    comp_e = [e // 2 for e in comp_e]
    for ci, comp in enumerate(comps):
        if comp_e[ci] > len(comp):
            return False, None, 0
    return True, comp_of, len(comps)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=16)
    ap.add_argument("--k", type=int, default=10)
    ap.add_argument("--c", type=float, default=3.0)
    ap.add_argument("--graphs", type=int, default=200)
    args = ap.parse_args()
    n, k, G = args.n, args.k, args.graphs

    all_subsets = list(combinations(range(n), k))
    masks = np.zeros((len(all_subsets), n), dtype=np.int8)
    for i, S in enumerate(all_subsets):
        masks[i, list(S)] = 1

    xs, xcs = [], []
    vol_hist = {}
    from decycling import graphs as GR  # noqa: F401
    for g in range(G):
        rng = np.random.default_rng(77000 + g)
        eu, ev = sample_er_edges(n, args.c, rng)
        adj_sets = [set() for _ in range(n)]
        for a, b in zip(eu.tolist(), ev.tolist()):
            adj_sets[a].add(b)
            adj_sets[b].add(a)
        sol = []
        for i, S in enumerate(all_subsets):
            ok, _, _ = pforest_components(adj_sets, S, n)
            if ok:
                sol.append(i)
        X = len(sol)
        if X == 0:
            xs.append(0); xcs.append(0)
            continue
        # 交换边：|AΔB| = 2 ⟺ 重叠 = k−1
        idx = np.array(sol)
        Sm = masks[idx]                      # (X, n)
        Ov = Sm @ Sm.T                       # (X, X)
        parent = list(range(X))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        # 单交换 = 同尺寸解对恰差 1 个顶点（j = k−1）
        ii, jj = np.nonzero(np.triu(Ov == k - 1, 1))
        for a, b in zip(ii.tolist(), jj.tolist()):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
        comps = {}
        for a in range(X):
            comps.setdefault(find(a), 0)
            comps[find(a)] += 1
        xc = len(comps)
        xs.append(X); xcs.append(xc)
        for v in comps.values():
            vol_hist[v] = vol_hist.get(v, 0) + v / X / G

    xs = np.array(xs, float); xcs = np.array(xcs, float)
    mx, mc = xs.mean(), xcs.mean()
    r_x = float((xs ** 2).mean() / mx ** 2) if mx > 0 else float("nan")
    r_c = float((xcs ** 2).mean() / mc ** 2) if mc > 0 else float("nan")
    s_dust = float(np.mean(np.log(np.maximum(xs, 1) / np.maximum(xcs, 1)))) / n
    out = {"n": n, "k": k, "kappa": k / n, "c": args.c, "graphs": G,
           "E_X": float(mx), "E_Xclass": float(mc),
           "ratio_X": r_x, "ratio_Xclass": r_c,
           "mean_log_classvolume_rate": s_dust,
           "classvolume_hist_top": sorted(vol_hist.items(),
                                          key=lambda x: -x[1])[:12]}
    print(f"n={n} k={k} (κ={k/n:.3f}): E[X]={mx:.2f} E[X_class]={mc:.2f} "
          f"| ratio_X={r_x:.3f} ratio_class={r_c:.3f} "
          f"| s_dust={s_dust:.5f}")
    print("  类体积分布（体积:质量占比）:",
          {int(a): round(b, 3) for a, b in out["classvolume_hist_top"][:6]})
    p = _out("finiten", "dust_class_count.json")
    Path(p).write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()

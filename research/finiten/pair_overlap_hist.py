# -*- coding: utf-8 -*-
"""R815: F17 判决实验——ER 上伪森林解空间对的 j-分辨重叠直方图.

问题（R814 的机制诊断）：E[X²]/E[X]² 的超额质量在哪个重叠区？
  - 若集中于 j/κ → 1（近对角 = 尘交换区）⟹ F17（尘规范固定）为正确靶点；
  - 若集中于中间 j（超几何均值区）或宽散 ⟹ 障碍另有所在，F17 早死。

方法：固定 (n, k)，随机图 × 全枚举 |A|=k 子集，标记伪森林解；每图内
对有序解对 (A,B) 按 j = |A∩B| 累计；聚合 P(j)（解对标度）并与独立基线
X²·B(j)（随机对的重叠超几何分布）对照；excess(j) = P(j) − indep(j)。
对照系综：同参数 CM(d=3)（M2 侧，R807-808 预言无超额）。

用法: python research/finiten/pair_overlap_hist.py [--n 16] [--k 10] [--c 3.0]
      [--graphs 300]
落盘: decycling_results/finiten/pair_overlap_hist.json
"""
import argparse
import json
import math
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling.paths import out as _out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402


def is_pforest_subset(adj_sets, S, n):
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
            if inset[b] and b > x:
                comp_e[comp_of[x]] += 1
                if comp_e[comp_of[x]] > len(comps[comp_of[x]]):
                    return False, comp_of, len(comps)
    return True, comp_of, len(comps)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=16)
    ap.add_argument("--k", type=int, default=10)
    ap.add_argument("--c", type=float, default=3.0)
    ap.add_argument("--graphs", type=int, default=300)
    ap.add_argument("--mode", default="er", choices=["er", "cm"])
    ap.add_argument("--d", type=int, default=3)
    args = ap.parse_args()
    n, k, G = args.n, args.k, args.graphs

    all_subsets = list(combinations(range(n), k))
    # 预计算子集-子集重叠矩阵的 j 值（对称，只算上三角含对角）
    J = np.zeros((len(all_subsets), len(all_subsets)), dtype=np.int16)
    masks = np.zeros((len(all_subsets), n), dtype=np.int8)
    for i, S in enumerate(all_subsets):
        masks[i, list(S)] = 1
    for i in range(len(all_subsets)):
        Ji = masks[i] @ masks.T
        J[i] = Ji

    hist = np.zeros(n + 1)          # 解对的重叠直方图（有序对）
    xs = []
    indep_num = np.zeros(n + 1)     # 独立基线的分子累计：X²·P_hyp(j)
    from decycling import graphs as GR
    for g in range(G):
        if args.mode == "er":
            rng = np.random.default_rng(40000 + g)
            eu, ev = sample_er_edges(n, args.c, rng)
        else:
            rng = np.random.default_rng(40000 + g)
            eu, ev = GR.sample_regular_edges(n, args.d, rng)
        adj_sets = [set() for _ in range(n)]
        for a, b in zip(eu.tolist(), ev.tolist()):
            adj_sets[a].add(b)
            adj_sets[b].add(a)
        sol = []
        comp_info = []
        for i, S in enumerate(all_subsets):
            ok, comp_of, ncomp = is_pforest_subset(adj_sets, S, n)
            if ok:
                sol.append(i)
                comp_info.append((comp_of, ncomp))
        X = len(sol)
        xs.append(X)
        if X == 0:
            continue
        # 独立基线（给定 X）：随机两解的重叠分布的期望由超几何近似
        # P_hyp(j) = C(k,j)C(n-k,k-j)/C(n,k)
        # 累计解对（有序，含对角）的真实重叠
        idx = np.array(sol)
        Jsol = J[np.ix_(idx, idx)]
        for jv, cnt in zip(*np.unique(Jsol, return_counts=True)):
            hist[jv] += cnt
        # 独立基线：X² × P_hyp(j)
        for j in range(max(0, 2 * k - n), k + 1):
            ph = (math.comb(k, j) * math.comb(n - k, k - j)
                  / math.comb(n, k))
            indep_num[j] += X * X * ph

    xs = np.array(xs, float)
    mx = xs.mean()
    ratio = float((xs ** 2).mean() / mx ** 2) if mx > 0 else float("nan")
    hist_norm = hist / hist.sum() if hist.sum() else hist
    indep_norm = indep_num / indep_num.sum() if indep_num.sum() else indep_num
    excess = hist_norm - indep_norm
    rows = [{"j": j, "pair_frac": float(hist_norm[j]),
             "indep_frac": float(indep_norm[j]),
             "excess": float(excess[j])} for j in range(n + 1)
            if hist_norm[j] > 0 or indep_norm[j] > 1e-6]
    out = {"mode": args.mode, "c": args.c, "d": args.d, "n": n, "k": k,
           "kappa": k / n, "graphs": G, "E_X": float(mx),
           "ratio_E2": ratio, "rows": rows}
    print(f"mode={args.mode} n={n} k={k} (κ={k/n:.3f}): E[X]={mx:.2f} "
          f"ratio={ratio:.4f}")
    # 近对角质量：j ≥ k-2 的对占比 vs 独立基线
    nd = sum(r["pair_frac"] for r in rows if r["j"] >= k - 2)
    ndi = sum(r["indep_frac"] for r in rows if r["j"] >= k - 2)
    print(f"  近对角质量 (j≥{k-2}): pair={nd:.4f} indep={ndi:.4f} "
          f"excess={nd-ndi:+.4f}")
    top = sorted(rows, key=lambda r: -r["excess"])[:5]
    print("  超额最大的 j:", [(r["j"], round(r["excess"], 4)) for r in top])
    p = _out("finiten", f"pair_overlap_hist_{args.mode}_{args.n}_{args.k}.json")
    Path(p).write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()

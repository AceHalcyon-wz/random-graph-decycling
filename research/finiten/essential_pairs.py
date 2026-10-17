# -*- coding: utf-8 -*-
"""第 53 轮：本质对概率 τ̄ 的有限 n 验证（P1b 边际分解另一半）。

R40 边际恒等式 X_{n+1}-X_n = s_{n+1} + q_n·τ̄_n，s = 本质顶点概率（R46 已刻画），
τ̄ = 时间平均本质对概率 = P(随机对在一切最大森林的**同一树**)。

判据（类比 R46 的 φ(C-v)=φ(C)）：对 (u,v)，在一切最大森林同一树 ⟺
对每个最大森林 F，u,v ∈ F 且 G[F] 中 u,v 连通（同一分量）。

全枚举一切最大森林，统计 τ̄ 并按下标核度 (d_u, d_v) 分类。
"""
import argparse
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges, two_core_np, is_forest


def essential_pairs(ei, ej, n, core_vertices):
    """返回本质对比例 τ̄ 与 (核度 i, 核度 j) 分类。

    对每对核心顶点 (u,v)：在一切最大森林同一树 ⟺ 每个最大森林 F 中 u,v 同分量。
    """
    n_core = len(core_vertices)
    if n_core > 13:
        raise ValueError("n_core 过大")
    deg = np.bincount(ei, minlength=n) + np.bincount(ej, minlength=n)
    core_deg = deg[core_vertices]
    cidx = {v: i for i, v in enumerate(core_vertices)}
    # 全枚举最大森林
    best_f = -1
    best_masks = []
    for mask in range(1 << n_core):
        size = mask.bit_count()
        if size <= best_f:
            continue
        alive = np.zeros(n, dtype=bool)
        for i, v in enumerate(core_vertices):
            if mask >> i & 1:
                alive[v] = True
        if is_forest(ei, ej, alive)[0]:
            if size > best_f:
                best_f = size
                best_masks = [mask]
            elif size == best_f:
                best_masks.append(mask)
    # 每个最大森林的连通分量（核心索引 -> 分量根）
    comps = []
    for mask in best_masks:
        parent = list(range(n_core))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for a, b in zip(ei.tolist(), ej.tolist()):
            ia, ib = cidx.get(a), cidx.get(b)
            if ia is None or ib is None:
                continue
            if not (mask >> ia & 1) or not (mask >> ib & 1):
                continue
            ra, rb = find(ia), find(ib)
            if ra != rb:
                parent[ra] = rb
        comps.append([find(i) for i in range(n_core)])
    # 本质对：每对 (i,j) 在每个 mask 中同分量
    n_pairs = 0
    ess_pairs = 0
    per_deg = {}
    for i in range(n_core):
        for j in range(i + 1, n_core):
            same_all = True
            for mask, comp in zip(best_masks, comps):
                if not (mask >> i & 1) or not (mask >> j & 1):
                    same_all = False
                    break
                if comp[i] != comp[j]:
                    same_all = False
                    break
            n_pairs += 1
            key = (int(core_deg[i]), int(core_deg[j]))
            a, b = per_deg.get(key, (0, 0))
            per_deg[key] = (a + (1 if same_all else 0), b + 1)
            if same_all:
                ess_pairs += 1
    return ess_pairs / n_pairs if n_pairs else 0.0, per_deg, n_pairs


def run(c, ns, samples, out_json):
    rng = np.random.default_rng(20260903)
    detail = {}
    for n in ns:
        tau_vals = []
        per_deg_all = {}
        for s in range(samples):
            ei, ej = sample_er_edges(n, c, rng)
            alive, ae, n_core, m_core, deg_core = two_core_np(n, ei, ej)
            cv = np.flatnonzero(alive).tolist()
            if not cv or len(cv) > 13:
                continue
            tau, per_deg, npair = essential_pairs(ei, ej, n, cv)
            if npair == 0:
                continue
            tau_vals.append(tau)
            for k, v in per_deg.items():
                a, b = per_deg_all.get(k, (0, 0))
                per_deg_all[k] = (a + v[0], b + v[1])
        tau_mean = float(np.mean(tau_vals)) if tau_vals else float("nan")
        detail[str(n)] = dict(tau_mean=tau_mean,
                              pairs={str(k): dict(ess=v[0], tot=v[1])
                                     for k, v in sorted(per_deg_all.items())})
        print(f"c={c} n={n}: tau_mean={tau_mean:.4f} "
              f"(#graphs={len(tau_vals)})", flush=True)
    out = dict(c=c, detail=detail)
    if out_json:
        with open(out_json, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=1, ensure_ascii=False)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--c", type=float, default=3.0)
    ap.add_argument("--n", type=int, nargs="+", default=[9, 11])
    ap.add_argument("--samples", type=int, default=40)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    out = args.out or (r"D:\Users\15272\Desktop\AI4MATH\decycling_results"
                       rf"\finiten\essential_pairs_c{args.c:g}.json")
    run(args.c, args.n, args.samples, out)
    print(f"done -> {out}")


if __name__ == "__main__":
    main()

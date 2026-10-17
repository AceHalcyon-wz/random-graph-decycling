# -*- coding: utf-8 -*-
"""第 46 轮：核内本质顶点比例 s_core 的有限 n 验证（方案 C）。

判据（第 45/46 轮纸面）：v ∈ C 在一切最大森林 ⟺ φ(C−v) = φ(C)
⟺ f(C−v) = f(C)−1。小 n 全枚举找一切最大森林，统计本质顶点按核度 d_C(v)
分类，对照估计 s_core ≈ Σ_{j≤J−1}π_j + θ·π_J（(J,θ)=定理 D 度阈值）。

用法: python essential_vertices.py --c 3 --n 10 12 --samples 200
"""
import argparse
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges, two_core_np, is_forest


def essential_by_degree(ei, ej, n, core_vertices):
    """返回 (核度数组, 本质布尔数组) 对每个核内顶点。"""
    n_core = len(core_vertices)
    if n_core > 15:
        raise ValueError(f"n_core={n_core} 过大，2^n 枚举不可行")
    # 核度
    deg = np.bincount(ei, minlength=n) + np.bincount(ej, minlength=n)
    core_deg = deg[core_vertices]
    # 全枚举子集找最大森林
    best_f = -1
    best_masks = []
    for mask in range(1 << n_core):
        size = mask.bit_count()
        if size <= best_f:
            continue  # 不可能成为更大的森林
        alive = np.zeros(n, dtype=bool)
        alive[core_vertices] = False
        # 只点亮 mask 内的核顶点
        for i, v in enumerate(core_vertices):
            if mask >> i & 1:
                alive[v] = True
        ok = is_forest(ei, ej, alive)[0]
        if ok:
            if size > best_f:
                best_f = size
                best_masks = [mask]
            elif size == best_f:
                best_masks.append(mask)
    # 本质顶点：在一切最大森林（mask 中恒为 1）
    essential = np.ones(n_core, dtype=bool)
    for i in range(n_core):
        bit = 1 << i
        for mask in best_masks:
            if not (mask & bit):
                essential[i] = False
                break
    return core_deg, essential, best_f, len(best_masks)


def run(c, ns, samples, out_json):
    rng = np.random.default_rng(20260903)
    agg = {}  # 全局: (c, n) -> {core_deg -> (ess, tot)}
    detail = {}
    for n in ns:
        per_deg = {}
        for s in range(samples):
            ei, ej = sample_er_edges(n, c, rng)
            alive, ae, n_core, m_core, deg_core = two_core_np(n, ei, ej)
            core_vertices = np.flatnonzero(alive).tolist()
            if len(core_vertices) == 0 or len(core_vertices) > 15:
                continue
            cd, ess, bf, nbm = essential_by_degree(ei, ej, n, core_vertices)
            for d, e in zip(cd.tolist(), ess.tolist()):
                key = int(d)
                a, b = per_deg.get(key, (0, 0))
                per_deg[key] = (a + int(e), b + 1)
        detail[str(n)] = {str(k): dict(ess=v[0], tot=v[1],
                                       ratio=v[0] / v[1]) for k, v in
                          sorted(per_deg.items())}
        print(f"c={c} n={n}: " + ", ".join(
            f"d={k}:{v[0]}/{v[1]}={v[0]/v[1]:.2f}"
            for k, v in sorted(per_deg.items())), flush=True)
    agg = dict(c=c, ns=detail)
    if out_json:
        with open(out_json, "w", encoding="utf-8") as f:
            json.dump(agg, f, indent=1, ensure_ascii=False)
    return agg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--c", type=float, default=3.0)
    ap.add_argument("--n", type=int, nargs="+", default=[10, 12])
    ap.add_argument("--samples", type=int, default=200)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    out = args.out or (
        r"D:\Users\15272\Desktop\AI4MATH\decycling_results\finiten"
        rf"\essential_core_c{args.c:g}.json")
    run(args.c, args.n, args.samples, out)
    print(f"done -> {out}")


if __name__ == "__main__":
    main()

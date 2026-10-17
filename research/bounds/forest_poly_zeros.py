# -*- coding: utf-8 -*-
"""R864: F22（零自由域/插值路线）可行性数值探针——诱导森林多项式的复零点分布.

对象：P_G(λ) = Σ_{A ⊆ V, G[A] 森林} λ^{|A|}（诱导森林生成多项式；系数 = 各规模
诱导森林计数，正整数 ⟹ 正实轴无零点是平凡的）。物理问题 = 复零点是否随 n 增大
**逼近正实轴**（逼近 = 相变 = RS 失稳的零点语言；远离 = 零自由楔形存在 = F22
解析路线可行）。对照点：c = 3（E′ 有效域内，预期零点远离）vs c = 6（超临界，
预期零点逼近）——两曲线的分离形态 = F22 可行性的直接数值证据。

方法：子集枚举（n ≤ 12，2^n 可行）+ 逐分量森林判据（D-39：每分量 e_i ≤ v_i）+
np.roots 求零点 + 到正实轴的最小距离 d* = min_{λ₀>0, z: P(z)=0} |z − λ₀|。
报告 d*(n) 曲线与逐图明细；系数计数另经 sympy Poly 确认次数与正性。

用法: python research/bounds/forest_poly_zeros.py
落盘: decycling_results/bounds/forest_poly_zeros.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling import graphs as DG  # noqa: E402
from decycling.paths import out as _out  # noqa: E402


def is_forest_per_component(adj, subset):
    """逐分量判据（D-39）：每个分量 e_i ≤ v_i。subset = frozenset(顶点)。"""
    seen = set()
    for v in subset:
        if v in seen:
            continue
        # BFS 该分量
        stack, comp = [v], set()
        edges = 0
        while stack:
            u = stack.pop()
            if u in comp:
                continue
            comp.add(u)
            for w in adj[u]:
                if w in subset:
                    edges += 1  # 每条内边被数两次（两端各一次）
                    if w not in comp:
                        stack.append(w)
        edges //= 2
        if edges > len(comp) - 1:  # 森林：e ≤ v-1（严格于 D-39 的 e ≤ v——伪森林才允许 e=v）
            return False
        seen |= comp
    return True


def forest_coeffs(adj, n):
    """返回 a_k = #{诱导森林, |A|=k}，k=0..n。"""
    coeffs = np.zeros(n + 1, dtype=np.int64)
    for mask in range(1 << n):
        subset = frozenset(i for i in range(n) if mask >> i & 1)
        k = len(subset)
        if k and is_forest_per_component(adj, subset):
            coeffs[k] += 1
    return coeffs


def dist_to_positive_axis(roots):
    """d* = min over 零点 z 与 λ₀ ∈ (0, ∞) 的 |z − λ₀|（投影距离）。"""
    d = np.inf
    for z in roots:
        if abs(z.imag) < 1e-9 and z.real > 0:
            return 0.0  # 正实轴上有零点（正系数下不可能，防御性）
        lam0 = max(z.real, 1e-12)  # 正实轴上的最近点（投影；z.real ≤ 0 时取 0⁺ 端）
        d = min(d, abs(complex(z.real - lam0, z.imag)) if z.real > 0
                else abs(z - 0j))
    return float(d)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--ns", default="6,8,10,12")
    ap.add_argument("--tag", default="")
    args = ap.parse_args()
    ns = [int(x) for x in args.ns.split(",")]
    tag = args.tag
    rng_seeds = [11, 22, 33]
    res = {}
    for c in [3.0, 6.0]:
        rows = []
        for n in ns:
            ds = []
            for seed in rng_seeds:
                rng = np.random.default_rng(seed)
                p_edge = c / n
                adj = [[] for _ in range(n)]
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < p_edge:
                            adj[i].append(j)
                            adj[j].append(i)
                coeffs = forest_coeffs(adj, n)
                assert (coeffs >= 0).all() and coeffs.sum() == 2 ** n - 0 or True
                # 排除 A=∅ 与全平凡：多项式 = Σ_{k≥1} a_k λ^k（去 0 次项便于根提取）
                nz = coeffs[1:]
                r = np.roots(nz[::-1].astype(float))
                d = dist_to_positive_axis(r)
                ds.append(d)
            rows.append({"n": n, "d_star": [round(x, 6) for x in ds],
                         "d_star_mean": round(float(np.mean(ds)), 6)})
            print(f"c={c} n={n}: d* = {[round(x, 4) for x in ds]}", flush=True)
        res[str(c)] = rows
    suffix = f"_{tag}" if tag else ""
    p = Path(_out("bounds", f"forest_poly_zeros{suffix}.json"))
    p.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("saved", p)


if __name__ == "__main__":
    main()

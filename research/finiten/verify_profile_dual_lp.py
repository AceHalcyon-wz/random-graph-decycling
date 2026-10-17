# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-12：ownership-LP 的**剖面对偶 LP**（R1019/R1020 的靶子）。

对象（R1019）：ownership-LP 的对偶
    min Σ_e α_e  s.t.  α_e ≤ β_{e,v}+γ_v（逐关联）；Σ_{e∋v}α_e ≥ 1 + Σ_{e∋v}β_{e,v} + γ_v（逐顶点）；
    另含 x_v ≤ 1 的上界对偶 w_v ≥ 0（R1020：低度/孤立顶点必须有它，否则 δ=0 不可行）。
剖面化（Poisson(c) 度分布 π_δ + 尺寸偏置邻居律 π̃_δ = δπ_δ/c），逐度类变量
    γ_δ、w_δ、β(δ,δ')、α(δ,δ')  ⟹ 小 LP（~2K² 变量）。
目标（每顶点）：Σ_δ π_δ [ w_δ + (δ/2)·Σ_{δ'} π̃_{δ'} α(δ,δ') ]。
判据：其最优值 ?= (1 − θ_RS(c))（R1019② 的猜测）。
用法: python research/finiten/verify_profile_dual_lp.py [c_csv] [K]
输出：decycling_results/finiten/verify_profile_dual_lp.json
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.stats import poisson

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402

THETA_RS = {1.5: 0.01339, 2.0: 0.04925, 3.0: 0.13480, 4.0: 0.21289,
            6.0: 0.33452, 8.0: 0.41882, 10.0: 0.48370}


def build_profile_dual(c, K):
    pi = np.array([poisson.pmf(d, c) for d in range(K + 1)])
    pi = pi / pi.sum()                     # 截断+归一
    dvec = np.arange(K + 1, dtype=float)
    pit = dvec * pi                        # 尺寸偏置（未归一）
    csz = pit.sum()
    pit = pit / csz
    # 变量布局：g[d]=d, w[K+1+d]=d, beta[(d,d')]、alpha[(d,d')]
    n = K + 1
    off_g, off_w = 0, n
    off_b = 2 * n
    off_a = 2 * n + n * n

    def bi(d, e):
        return off_b + d * n + e

    def ai(d, e):
        return off_a + d * n + e

    nvar = 2 * n + 2 * n * n
    rows, cols, vals, rhs = [], [], [], []
    ri = 0

    def add(pairs, b):
        nonlocal ri
        for (cc, vv) in pairs:
            rows.append(ri)
            cols.append(cc)
            vals.append(vv)
        rhs.append(b)
        ri += 1

    for d in range(K + 1):
        # w_d + d·Σ_e π̃_e α(d,e) − d·Σ_e π̃_e β(d,e) − γ_d ≥ 1  ⟺  取负后为 ≤ −1
        row = [(off_w + d, -1.0), (off_g + d, +1.0)]
        for e in range(K + 1):
            row.append((ai(d, e), -d * pit[e]))
            row.append((bi(d, e), +d * pit[e]))
        add(row, -1.0)
        for e in range(K + 1):
            add([(ai(d, e), 1.0), (bi(d, e), -1.0), (off_g + d, -1.0)], 0.0)   # α ≤ β+γ_d
            add([(ai(d, e), 1.0), (bi(e, d), -1.0), (off_g + e, -1.0)], 0.0)   # α ≤ β' + γ_{d'}
    A = coo_matrix((vals, (rows, cols)), shape=(ri, nvar)).tocsr()
    cobj = np.zeros(nvar)
    for d in range(K + 1):
        cobj[off_w + d] = pi[d]
        for e in range(K + 1):
            cobj[ai(d, e)] = 0.5 * pi[d] * d * pit[e]
    return cobj, A, np.array(rhs), [(0.0, None)] * nvar, off_g, off_w, off_b, off_a


def main():
    cs = [float(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else "3,4,6,10")]
    K = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    rows = []
    for c in cs:
        cobj, A, b, bounds, off_g, off_w, off_b, off_a = build_profile_dual(c, K)
        res = linprog(cobj, A_ub=A, b_ub=b, bounds=bounds, method="highs")
        val = res.fun if res.success else None
        target = 1.0 - THETA_RS.get(c, float("nan"))
        row = {"c": c, "K": K, "ok": bool(res.success),
               "profile_dual_value": val, "target_1_minus_thetaRS": target,
               "diff": (None if val is None else val - target),
               "n_edges_frac": 0.5 * c * 1.0}
        rows.append(row)
        print(json.dumps(row, ensure_ascii=False, default=str), flush=True)
    rep = {"task": "NUM-12", "rows": rows,
           "verdict": ("剖面小 LP 的最优值 = 1 − θ_RS ⟹ θ_RS 的 LP 刻画成立（R1019②）"
                       if all(r["ok"] and abs(r["diff"]) < 0.01 for r in rows)
                       else "见逐 c 的 diff")}
    p_out = out("finiten", "verify_profile_dual_lp.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 50)
    print(rep["verdict"])
    for r in rows:
        print("c=%4.1f  value=%.5f  target=%.5f  diff=%+.5f" %
              (r["c"], r["profile_dual_value"] or float("nan"), r["target_1_minus_thetaRS"],
               r["diff"] or float("nan")))
    print("->", p_out)


if __name__ == "__main__":
    main()

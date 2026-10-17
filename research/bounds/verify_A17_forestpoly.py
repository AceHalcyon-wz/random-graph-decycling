# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 SYM-1：A17 森林多项式族（R866-B / R867-A / R868-A / R869-A）的符号 + 暴力双重验证。

验证对象（权威文档附录 A/A17 的参数）：
  R866-B  单圈图 P_G(x) = (1+x)^n - x^L (1+x)^(n-L)，零点满足 (1+x)/x = e^{2*pi*i*k/L} ⟹ Re x = -1/2
  R867-A  theta(p,q,r) 容斥闭式 P = (1+x)^k - sum_{i<j} x^(p_i+p_j)(1+x)^(k-p_i-p_j) + 2 x^k
  R868-A  Cayley 坐标 t = x/(1+x) 下的精确零方程 1 = t^(p+q) + t^(p+r) + t^(q+r) - 2 t^k
  R869-A  K_{2,n} 闭式 P = (1+2x)(1+x)^n + x^2 + n x^3，及零点 x_n ~ -Theta(ln n / n)
  R955(i) 单边数不等式 e(A) <= |A| 不充分（显式反例：bowtie ∪ 树，e = |A| 但不可行）

方法：sympy 精确展开 + 暴力枚举（独立于公式的第三方路径）+ nroots 数值零点。
纪律：每个断言都走"公式 ⟷ 暴力枚举"双路；不一致立即判 bug 并落盘。
输出：decycling_results/finiten/verify_a17_forestpoly.json
"""
from __future__ import annotations

import json
import os
import sys
import itertools

import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import numpy as np  # noqa: E402
from decycling.paths import out  # noqa: E402

x = sp.symbols("x")
t = sp.symbols("t")


# ---------------------------------------------------------------------------
# 独立暴力路径：给定 (n, edges)，数 size-k 诱导森林（EGF 系数检查）
# ---------------------------------------------------------------------------
def _acyclic(n, edges, mask):
    """并查集（不复用任何公式簿记）。"""
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for (u, v) in edges:
        if not (mask >> u) & 1 or not (mask >> v) & 1:
            continue
        ru, rv = find(u), find(v)
        if ru == rv:
            return False
        parent[ru] = rv
    return True


def forest_poly_brute(n, edges):
    """P_G 的系数列表 [N_0, ..., N_n]（N_k = # 诱导森林 size k）。"""
    coeff = [0] * (n + 1)
    for mask in range(1 << n):
        if _acyclic(n, edges, mask):
            coeff[bin(mask).count("1")] += 1
    return coeff


def poly_from_coeff(coeff):
    return sum(sp.Integer(c) * x**k for k, c in enumerate(coeff))


# ---------------------------------------------------------------------------
# 图构造
# ---------------------------------------------------------------------------
def theta_graph(p, q, r):
    """两个分支点 u=0, v=1，三条内部不相交路，长度 p,q,r（各含 p-1 个内点）。"""
    edges, nxt = [], 2
    for length in (p, q, r):
        prev = 0
        for _ in range(length - 1):
            edges.append((prev, nxt))
            prev = nxt
            nxt += 1
        edges.append((prev, 1))
    return nxt, edges


def k2n_graph(n):
    """K_{2,n}：两 hub(0,1) + n 个度-2 中点。"""
    edges = []
    for i in range(n):
        edges.append((0, 2 + i))
        edges.append((1, 2 + i))
    return n + 2, edges


def cycle_with_path(ell, tail):
    """C_ell 加一条 tail 长的路径（唯一圈 = C_ell）。"""
    edges = [(i, (i + 1) % ell) for i in range(ell)]
    prev = 0
    nxt = ell
    for _ in range(tail):
        edges.append((prev, nxt))
        prev = nxt
        nxt += 1
    return nxt, edges


def bowtie_plus_tree():
    """bowtie（两三角共享顶点 0）+ 3-点路径（独立分量）。e(A)=|A| 但 A 不可行。"""
    edges = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]  # bowtie: V={0..4}
    edges += [(5, 6), (6, 7)]                                 # path on 3 vertices
    return 8, edges


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main():
    rep = {"task": "SYM-1", "round": "A29-verify", "checks": {}, "failures": []}

    # ---- R866-B：单圈闭式 + Re x = -1/2 恒等式 ----
    r866 = []
    for ell, tail in [(3, 0), (4, 1), (5, 2), (6, 0), (7, 3)]:
        n, edges = cycle_with_path(ell, tail)
        brute = poly_from_coeff(forest_poly_brute(n, edges))
        closed = (1 + x) ** n - x**ell * (1 + x) ** (n - ell)
        ok = sp.simplify(sp.expand(brute - closed)) == 0
        # 恒等式 Re(1/(e^{i theta}-1)) = -1/2
        th = sp.symbols("theta", real=True)
        ident = sp.simplify(sp.re(1 / (sp.exp(sp.I * th) - 1)) + sp.Rational(1, 2))
        r866.append({"ell": ell, "tail": tail, "n": n,
                     "closed_form_matches_brute": bool(ok),
                     "Re_identity_zero": bool(sp.simplify(ident) == 0)})
    rep["checks"]["R866B"] = r866
    if not all(r["closed_form_matches_brute"] for r in r866):
        rep["failures"].append("R866B closed form mismatch")

    # ---- R867-A / R868-A：theta 块 ----
    r867 = []
    for (p, q, r) in [(2, 2, 2), (2, 2, 3), (2, 2, 4), (2, 3, 3), (3, 3, 3), (2, 3, 4)]:
        n, edges = theta_graph(p, q, r)
        k = p + q + r - 1
        assert n == k, (n, k)
        brute = poly_from_coeff(forest_poly_brute(n, edges))
        closed = (1 + x) ** k - sum(
            x ** (a + b) * (1 + x) ** (k - a - b)
            for a, b in [(p, q), (p, r), (q, r)]
        ) + 2 * x**k
        ok_closed = sp.simplify(sp.expand(brute - closed)) == 0
        # Cayley 坐标零方程（R868-A）：P 应 = (1+x)^k * [1 - t^(p+q) - t^(p+r) - t^(q+r) + 2 t^k]
        expr = sp.expand(closed.subs(x, t / (1 - t)) * (1 - t) ** k)
        rhs = 1 - t ** (p + q) - t ** (p + r) - t ** (q + r) + 2 * t**k
        ok_cayley = sp.simplify(sp.expand(expr - rhs)) == 0
        roots = sp.nroots(sp.Poly(closed, x), n=30)
        roots = [complex(z) for z in roots]
        d_abs = min(abs(z) for z in roots)                             # |z| 口径
        d_re = min(abs(z.real) for z in roots)                         # |Re| 口径
        d_ray = min((abs(z.imag) if z.real >= 0 else abs(z)) for z in roots)  # 到正实射线
        r867.append({"p": p, "q": q, "r": r, "k": k,
                     "closed_form_matches_brute": bool(ok_closed),
                     "cayley_zero_eq_matches": bool(ok_cayley),
                     "roots": [[round(z.real, 6), round(z.imag, 6)] for z in roots],
                     "d_abs": round(d_abs, 6), "d_re": round(d_re, 6),
                     "d_ray": round(d_ray, 6)})
    rep["checks"]["R867A_R868A"] = r867
    if not all(r["closed_form_matches_brute"] and r["cayley_zero_eq_matches"] for r in r867):
        rep["failures"].append("R867/R868 mismatch")

    # ---- R869-A：K_{2,n} 闭式 + 零点渐近 ----
    r869 = []
    for n in range(2, 8):
        nv, edges = k2n_graph(n)
        brute = poly_from_coeff(forest_poly_brute(nv, edges))
        closed = (1 + 2 * x) * (1 + x) ** n + x**2 + n * x**3
        ok = sp.simplify(sp.expand(brute - closed)) == 0
        r869.append({"n": n, "closed_form_matches_brute": bool(ok)})
    # 零点渐近（n = 3..16）：逼近原点的负实根
    asym = []
    for n in range(3, 17):
        P = (1 + 2 * x) * (1 + x) ** n + x**2 + n * x**3
        roots = [complex(z) for z in sp.nroots(sp.Poly(P, x), n=25)]
        neg = [z.real for z in roots if abs(z.imag) < 1e-18 and z.real < 0]
        xmin = min(neg, key=abs) if neg else None
        asym.append({"n": n, "x_min": None if xmin is None else round(xmin, 8),
                     "n_abs_x_over_ln_n": None if xmin is None else round(n * abs(xmin) / np.log(n), 4)})
    rep["checks"]["R869A"] = {"closed_form": r869, "zero_asymptotics": asym}
    if not all(r["closed_form_matches_brute"] for r in r869):
        rep["failures"].append("R869A closed form mismatch")

    # ---- R955(i)：单边数不等式不充分（显式反例） ----
    n, edges = bowtie_plus_tree()
    cnt = np.array([bin(m).count("1") for m in range(1 << n)])
    feas = np.array([_acyclic(n, edges, m) for m in range(1 << n)], dtype=bool)
    ecount = np.zeros(1 << n, dtype=int)
    masks = np.arange(1 << n)
    for (u, v) in edges:
        em = (1 << u) | (1 << v)
        ecount += ((masks & em) == em).astype(int)
    A_all = (cnt == n)  # 全顶点集
    witness = {
        "A_equals_V": True, "|A|": n, "e(A)": int(ecount[A_all][0]),
        "e_eq_absA": bool(int(ecount[A_all][0]) == n),
        "feasible": bool(feas[A_all][0]),
        "single_ineq_sufficient": bool(feas[A_all][0]),
    }
    # 再做一个"violation of ALL subsets"扫描：找 e(A)<=|A| 但不可行的最小规模例子
    viol = int(np.sum((ecount <= cnt) & (~feas)))
    rep["checks"]["R955i"] = {"witness": witness, "n_infeasible_with_e_le_absA": viol}
    if witness["feasible"]:
        rep["failures"].append("R955(i) witness is feasible (should be infeasible)")

    rep["ok"] = len(rep["failures"]) == 0
    p_out = out("finiten", "verify_a17_forestpoly.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1)
    print(json.dumps({"ok": rep["ok"], "failures": rep["failures"], "out": p_out},
                     ensure_ascii=False))
    print("R867 d* (|z| metric):", [(f"{r['p']}{r['q']}{r['r']}", r["d_abs"]) for r in r867])
    print("R869 asym (n, n|x|/ln n):", [(a["n"], a["n_abs_x_over_ln_n"]) for a in asym])


if __name__ == "__main__":
    main()

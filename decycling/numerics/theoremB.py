# -*- coding: utf-8 -*-
"""
定理 B (一阶矩 / 退火下界) 的数值判定.

疑点背景: 定理 B 的指数
    s_user(a,c) = H(a) - c a^2/2 + a ln(c a) + 1/(2c)
中 +1/(2c) 项的来源与正确性. 候选对照:
    s_tree   裸树版本 (偏小, 漏 +1/(2c))
    s_forest 有根森林候选 (偏大, 误用有根计数)
    s_raw    仅熵-边项

数学恒等式 (全部精确, 无近似, 见 egf 模块 docstring):
  E[# induced forests of size k] = binom(n,k)(1-p)^K Sum_j N_j(k) x^{k-j}
  Sum_j N_j(k) x^{k-j} = x^k k! [u^k] exp(T(u)/x),  T = y - y^2/2, y = u e^y

检查项:
  V1  k <= 6 暴力枚举全体边子集 <-> EGF 递推; 森林总数对 OEIS A001858
  V2  Cauchy 方向: 精确 lnE/n <= s_user + O(ln n / n)  (定理 B 是 E 的上界)
  V3  指数外推: 固定 (c, alpha), n = 500..4000 的 s_n -> s_true, 与四个候选比
  V4  数值零点 alpha_num(c) 与解析 alpha*(c) 对照; 给出最优一阶矩界
  V5  解析前提: g(1/c) > 0, g(1) < 0, 严格凹, 唯一根
"""
import os

import numpy as np
from math import log

from ..combinatorics import egf
from ..graphthy import mathcore as mc
from ..paths import out as _out

DEFAULT_C = [1.5, 2.0, 3.0, 4.0, 8.0]
DEFAULT_N = [500, 1000, 2000, 4000]

# OEIS A001858: n 个标号顶点上的森林总数
KNOWN_TOTALS = {1: 1, 2: 2, 3: 7, 4: 38, 5: 291, 6: 2938}


def v1_selfcheck(kmax=5, xs=(0.1, 1.0, 3.7), verbose=True):
    """V1: 暴力枚举 vs EGF 递推."""
    if verbose:
        print("== V1: brute force vs EGF recurrence ==")
    ok = True
    for k in range(1, kmax + 1):
        cnt = egf.brute_force_forest_counts(k)
        tot = sum(cnt)
        good = tot == KNOWN_TOTALS[k]
        ok &= good
        if verbose:
            print(f"  k={k}: total forests = {tot} (expected {KNOWN_TOTALS[k]}) "
                  f"{'OK' if good else 'FAIL'}")
        for x in xs:
            lhs = sum(cnt[e] * x ** e for e in range(k + 1))
            rhs = k ** 0 * _egf_value(k, x)
            rel = abs(lhs - rhs) / max(1e-300, abs(lhs))
            ok &= rel < 1e-9
            if verbose:
                print(f"    x={x}: brute={lhs:.10g}  EGF={rhs:.10g}  "
                      f"rel={rel:.2e} {'OK' if rel < 1e-9 else 'FAIL'}")
    if verbose:
        print("  V1", "PASSED" if ok else "FAILED")
    return ok


def _egf_value(k, x):
    """x^k * k! * [u^k] exp(T(u)/x) 的数值 (对数域回代)."""
    import math
    lnA = egf.logA_table(k, x)
    return math.exp(k * math.log(x) + math.lgamma(k + 1) + lnA[k])


def v5_checks(cs=(1.25, 1.5, 2.0, 3.0, 4.0, 8.0, 16.0), verbose=True):
    """V5: 定理 B 的解析前提 (区间非空, 严格凹, 根唯一)."""
    if verbose:
        print("== V5: analytic premises of Theorem B ==")
    ok = True
    for c in cs:
        g_lo = mc.g_theoremB(1.0 / c, c)
        g_hi = mc.g_theoremB(1.0 - 1e-9, c)
        a = np.linspace(1 / c + 1e-6, 1 - 1e-6, 400)
        g2 = np.diff(np.array([mc.g_theoremB(x, c) for x in a]), 2).max()
        a_star = mc.alpha_star(c)
        mono = all(mc.g_theoremB(x, c) > 0
                   for x in np.linspace(1 / c, a_star - 1e-4, 50))
        good = g_lo > 0 and g_hi < 0 and g2 < 1e-9 and mono
        ok &= good
        if verbose:
            print(f"  c={c:>5}: g(1/c)={g_lo:+.4f}>0 {g_lo > 0} | "
                  f"g(1)={g_hi:+.4f}<0 {g_hi < 0} | concave {g2 < 1e-9} | "
                  f"alpha*={a_star:.6f}, 1-a*={1 - a_star:.6f}")
    if verbose:
        print("  V5", "PASSED" if ok else "FAILED")
    return ok


def exponent_scan(c_list=None, n_list=None, alpha_extra=None):
    """V2-V4 的原始数据: 精确 ln E[# forests] / n 在 (c, alpha, n) 网格上."""
    c_list = DEFAULT_C if c_list is None else c_list
    n_list = DEFAULT_N if n_list is None else n_list
    res = {}
    for c in c_list:
        a_star = mc.alpha_star(c)
        grid = list(np.linspace(1 / c + 0.015, 0.99, 36))
        for da in (0.0, -0.01, +0.01, -0.02, +0.02):
            grid.append(a_star + da)
        if alpha_extra:
            grid += [a for a in alpha_extra if 1 / c + 0.01 < a < 0.995]
        grid = sorted(set(round(a, 5) for a in grid))
        rows = []
        for n in n_list:
            kmax = min(int(0.995 * n), n - 2)
            lnA = egf.logA_table(kmax, c / (n - c))
            for a in grid:
                k = int(round(a * n))
                if k < 1 or k > kmax:
                    continue
                s = egf.lnE_forests(n, k, c, lnA) / n
                rows.append(dict(n=n, alpha=a, s=s,
                                 s_user=egf.s_user(a, c),
                                 s_tree=egf.s_tree(a, c),
                                 s_forest=egf.s_forest(a, c),
                                 s_raw=egf.s_raw(a, c)))
        res[c] = dict(alpha_star=a_star, rows=rows)
    return res


def _roots_at(rows, n):
    """n 固定时 s(alpha) 的最大零点 (线性插值)."""
    pts = sorted((r["alpha"], r["s"]) for r in rows if r["n"] == n)
    roots = []
    for (a1, s1), (a2, s2) in zip(pts, pts[1:]):
        if s1 > 0 >= s2:
            roots.append(a1 + (a2 - a1) * s1 / (s1 - s2))
    return roots[-1] if roots else float("nan")


def analyze(res, verbose=True):
    """V2 (Cauchy 方向) / V3 (指数外推) / V4 (数值零点)."""
    if verbose:
        print("\n== V2/V3/V4: exact annealed exponent vs candidates ==")
    summary = []
    for c, dat in res.items():
        rows = dat["rows"]
        a_star = dat["alpha_star"]
        n_list = sorted(set(r["n"] for r in rows))
        if verbose:
            print(f"\n--- c = {c}  (alpha* = {a_star:.5f}, "
                  f"1-alpha* = {1 - a_star:.5f}) ---")
            print(f"{'alpha':>8} "
                  + " ".join(f"{'n=' + str(n):>10}" for n in n_list)
                  + f" {'s_user':>9} {'s_tree':>9} {'s_for':>9}")
            cand_a = sorted(set(round(r["alpha"], 5) for r in rows))
            picks = [a for a in cand_a if abs(a - a_star) < 1e-6] + \
                    [cand_a[i] for i in
                     range(0, len(cand_a), max(1, len(cand_a) // 6))]
            for a in sorted(set(picks))[:8]:
                vals = {r["n"]: r["s"] for r in rows if abs(r["alpha"] - a) < 1e-6}
                if verbose:
                    print(f"{a:>8.4f} "
                          + " ".join(f"{vals.get(n, float('nan')):>10.4f}"
                                     for n in n_list)
                          + f" {egf.s_user(a, c):>9.4f} {egf.s_tree(a, c):>9.4f} "
                            f"{egf.s_forest(a, c):>9.4f}")
        viol = max(r["s"] - r["s_user"] for r in rows)
        n_max = max(n_list)
        root_by_n = {n: _roots_at(rows, n) for n in n_list}
        root_by_n = {n: v for n, v in root_by_n.items() if v == v}
        a_num = root_by_n[max(root_by_n)] if root_by_n else float("nan")
        if verbose:
            print(f"  Cauchy check: max(s_n - s_user) = {viol:+.2e}  "
                  f"(should be <= O(ln n/n))")
            print(f"  numerical first-moment threshold alpha_num(c): "
                  f"{a_num:.5f} at n={n_max}")
            if len(root_by_n) >= 3:
                print("  root by n: "
                      + ", ".join(f"{n}:{root_by_n[n]:.4f}"
                                  for n in sorted(root_by_n)))
            print(f"  => optimal first-moment lower bound 1-alpha_num = "
                  f"{1 - a_num:.5f} vs Theorem B 1-alpha* = {1 - a_star:.5f}")
        summary.append(dict(c=c, alpha_star=a_star, alpha_num=a_num,
                            bound_user=1 - a_star,
                            bound_exact=(1 - a_num) if a_num == a_num else None,
                            root_by_n=root_by_n, cauchy_violation=viol))
    return summary


def run(verbose=True):
    """完整的定理 B 验证, 写入 theoremB_verification.json."""
    v1 = v1_selfcheck(verbose=verbose)
    v5 = v5_checks(verbose=verbose)
    if verbose:
        print(f"\n== exact E[# forests]: c in {DEFAULT_C}, n in {DEFAULT_N} "
              f"(log-domain EGF recurrence) ==")
    res = exponent_scan()
    summary = analyze(res, verbose=verbose)
    path = _out("firstmoment", "theoremB_verification.json")
    with open(path, "w") as fh:
        import json
        json.dump(dict(summary=summary,
                       rows={str(c): dat["rows"] for c, dat in res.items()}),
                  fh, indent=1)
    if verbose:
        print("\nsaved:", path)
        print("\nV1", "PASSED" if v1 else "FAILED",
              "| V5", "PASSED" if v5 else "FAILED")
    return dict(v1=v1, v5=v5, summary=summary)

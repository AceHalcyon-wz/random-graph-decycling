# -*- coding: utf-8 -*-
"""定理 E（伪森林松弛渐近免费）的一阶矩数值验证。

## 定理 E 的陈述（手稿 thm:E）
在 $\\mathbb G(n,c/n)$ 上 whp
$$E_0(G)/n \\ge 1-\\alpha^*(c)-o(1),\\qquad 0 \\le \\phi(G)-E_0(G)=o(n),$$
其中 $E_0$ 是空腔模型（Zhou 2013；占据子图每分量为树或单环分量 = 伪森林）
的基态能量，$\\phi$ 是去环数（占据子图必须是森林）。

## 本模块检验的命题
设 $A_k(x)=\\sum_{F\\ \\text{伪森林},|V(F)|=k} x^{|E(F)|}$，$A^f_k$ 为森林版，
$s_n(\\alpha)=\\frac1n\\ln\\mathbb E[\\#\\text{诱导(伪)森林 of size }\\alpha n]$。
定理 E 的解析部分断言
$$s_n^{\\mathrm{pseudo}}(\\alpha)-s_n^{\\mathrm{forest}}(\\alpha)
  =\\tfrac14\\ln k\\,/\\,n+O(1/n)\\to 0,$$
且两者同趋于 $g(\\alpha)=H(\\alpha)-\\tfrac c2\\alpha^2+\\alpha\\ln(c\\alpha)+\\tfrac1{2c}$。

机制：树分量按 $x^{|V|-1}$ 加权 $\\Rightarrow$ EGF 指数上是 $T_{\\rm ur}(v)/x$；
单环分量按 $x^{|V|}$ 加权 $\\Rightarrow$ 指数上是 $C(v)$（**不除 $x$**）。
$C(v)$ 在 $v=1/e$ 处只是对数发散（$C\\sim-\\tfrac14\\ln(2(1-ev))$），
故 $\\exp C$ 只是代数发散，系数仅多一个 $k^{1/4}$ 多项式因子 —— 指数率不变。

## 检验项
  V1  k ≤ 5 全体边子集的暴力枚举 ↔ 伪森林 EGF 递推（机器精度）
  V2  固定 (c, α)，n 递增：s_pseudo − s_forest 是否按 (1/4)ln k / n 衰减
  V3  两者是否同趋于 g(α)（从下方，因 Cauchy 界是上界）
  V4  s_pseudo ≥ s_forest 处处成立（森林是伪森林的特例；违反即实现有误）

## 来源
实现下沉自 `research/bounds/firstmoment_pseudoforest_egf.py`（第 6 轮迭代脚本）。
下沉后逐位一致，见 `logs/merge_verify_theoremE_20260831.json`。
"""
import math
import time
from collections import defaultdict

from ..combinatorics import egf
from ..graphthy import mathcore as mc

__all__ = [
    "KNOWN_PSEUDO_TOTALS", "v1_bruteforce", "exponent_pair",
    "v2_v3_scan", "analyze", "run",
]

#: 连通/非连通伪森林（每分量树或单环）的 labeled 计数，OEIS A134964 型序列。
#: 由 V1 的暴力枚举独立复核，用作 EGF 递推的绝对校准点。
KNOWN_PSEUDO_TOTALS = {1: 1, 2: 2, 3: 8, 4: 57, 5: 608}

#: 连通单环图计数（m=3,4,5）—— 用于钉死 unicyclic EGF 的系数。
KNOWN_UNICYCLIC = (1, 15, 222)


def v1_bruteforce(kmax=5, xs=(0.1, 1.0, 3.7), verbose=True):
    """V1: 暴力枚举 vs 伪森林 EGF 递推（机器精度）。"""
    if verbose:
        print("== V1: 伪森林 brute force vs EGF 递推 ==")
    lc = egf.unicyclic_ln_coeffs(kmax + 1)
    ok = True
    for k in range(1, kmax + 1):
        cnt = egf.brute_force_pseudoforest_counts(k)
        tot = sum(cnt)
        good = tot == KNOWN_PSEUDO_TOTALS[k]
        ok &= good
        if verbose:
            print(f"  k={k}: 伪森林总数 = {tot} "
                  f"(预期 {KNOWN_PSEUDO_TOTALS[k]}) {'OK' if good else 'FAIL'}")
        for x in xs:
            lhs = sum(cnt[e] * x ** e for e in range(k + 1))
            rhs = math.exp(k * math.log(x) + math.lgamma(k + 1)
                           + egf.logA_table_pseudo(k, x, lc)[k])
            rel = abs(lhs - rhs) / max(1e-300, abs(lhs))
            ok &= rel < 1e-9
            if verbose:
                print(f"    x={x:4.2f}: brute={lhs:.10g} EGF={rhs:.10g} "
                      f"rel={rel:.2e}")
    if verbose:
        un = [round(math.exp(lc[m] + math.lgamma(m + 1))) for m in range(3, 6)]
        print(f"  连通单环图计数 (m=3,4,5): {un} (预期 {list(KNOWN_UNICYCLIC)})")
        ok &= tuple(un) == KNOWN_UNICYCLIC
        print("  V1", "PASSED" if ok else "FAILED")
    return bool(ok)


def exponent_pair(c, alpha, n, lc_cache):
    """返回 (s_forest, s_pseudo) 在 (c, α, n) 处的精确指数。

    `lc_cache` 复用单环 EGF 系数表（按 kmax 缓存；该表是全程最贵的开销）。
    """
    k = int(round(alpha * n))
    kmax = min(int(0.995 * n), n - 2)
    if k < 1 or k > kmax:
        return None
    x = c / (n - c)
    if kmax not in lc_cache:
        lc_cache[kmax] = egf.unicyclic_ln_coeffs(kmax)
    lc = lc_cache[kmax]
    lnAf = egf.logA_table(kmax, x)
    lnAp = egf.logA_table_pseudo(kmax, x, lc)
    return (egf.lnE_forests(n, k, c, lnAf) / n,
            egf.lnE_pseudoforests(n, k, c, lnAp) / n)


def v2_v3_scan(cs=(1.5, 2.0, 3.0, 4.0, 8.0), ns=(500, 1000, 2000, 4000),
               das=(0.0, -0.01, 0.01), verbose=True):
    """V2/V3/V4: 指数对照。每个 c 取 α*(c) 及其邻域。"""
    lc_cache = {}
    rows = []
    for c in cs:
        a_star = mc.alpha_star(c)
        for da in das:
            a = round(a_star + da, 6)
            if not (1.0 / c + 0.005 < a < 0.99):
                continue
            for n in ns:
                t0 = time.time()
                pair = exponent_pair(c, a, n, lc_cache)
                if pair is None:
                    continue
                sf, sp = pair
                k = int(round(a * n))
                pred = 0.25 * math.log(k) / n          # 预测的 (1/4)ln k / n
                rows.append(dict(c=c, alpha=a, n=n, k=k,
                                 s_forest=sf, s_pseudo=sp,
                                 diff=sp - sf, diff_pred=pred,
                                 g=egf.s_user(a, c),
                                 gap_forest=egf.s_user(a, c) - sf,
                                 gap_pseudo=egf.s_user(a, c) - sp,
                                 secs=time.time() - t0))
                if verbose:
                    print(f"c={c:4.1f} a={a:.4f} n={n:5d} k={k:5d} | "
                          f"s_for={sf:+.6f} s_pse={sp:+.6f} | "
                          f"diff={sp - sf:.3e} pred={pred:.3e} | "
                          f"g-s_for={egf.s_user(a, c) - sf:+.5f} "
                          f"g-s_pse={egf.s_user(a, c) - sp:+.5f} "
                          f"({time.time() - t0:5.1f}s)", flush=True)
    return rows


def analyze(rows, verbose=True):
    """按 (c, α) 分组汇总判据 V2 / V3 / V4。"""
    by_key = defaultdict(list)
    for r in rows:
        by_key[(r["c"], r["alpha"])].append(r)
    checks = dict(v4_pseudo_ge_forest=True, v2_diff_decays=True,
                  v3_both_to_g=True)
    if verbose:
        print("\n== 汇总 (按 (c, α) 分组, n 递增) ==")
    summary = []
    for key in sorted(by_key):
        rs = sorted(by_key[key], key=lambda r: r["n"])
        c, a = key
        n_last = rs[-1]["n"]
        # V4: s_pseudo >= s_forest 处处成立
        v4 = all(r["diff"] >= -1e-12 for r in rs)
        checks["v4_pseudo_ge_forest"] &= v4
        # V2: diff 随 n 下降，末点量级与 (1/4)ln k/n 相符
        d_first, d_last = rs[0]["diff"], rs[-1]["diff"]
        v2a = d_last < d_first
        v2b = (rs[-1]["diff_pred"] > 0
               and 0.2 < d_last / rs[-1]["diff_pred"] < 5.0)
        checks["v2_diff_decays"] &= bool(v2a and v2b)
        # V3: 两者都从下方趋于 g(α)
        v3 = all(r["gap_forest"] > -1e-12 and r["gap_pseudo"] > -1e-12
                 for r in rs) and rs[-1]["gap_pseudo"] < rs[0]["gap_pseudo"]
        checks["v3_both_to_g"] &= bool(v3)
        if verbose:
            print(f"c={c:4.1f} a={a:.4f}: diff 首={d_first:.3e} 末={d_last:.3e} "
                  f"预测末={rs[-1]['diff_pred']:.3e} "
                  f"比值/预测={d_last / rs[-1]['diff_pred']:.2f} "
                  f"| g-s_pse: {rs[0]['gap_pseudo']:.5f} -> "
                  f"{rs[-1]['gap_pseudo']:.5f} | V4={v4} "
                  f"V2={v2a and v2b} V3={v3}")
        summary.append(dict(c=c, alpha=a, n_max=n_last,
                            diff_first=d_first, diff_last=d_last,
                            diff_pred_last=rs[-1]["diff_pred"],
                            ratio_last_over_pred=(d_last / rs[-1]["diff_pred"]
                                                  if rs[-1]["diff_pred"] else None),
                            gap_forest_last=rs[-1]["gap_forest"],
                            gap_pseudo_last=rs[-1]["gap_pseudo"],
                            v4=bool(v4), v2=bool(v2a and v2b), v3=bool(v3)))
    if verbose:
        print("\n判据:", checks)
    return summary, checks


def run(cs=(1.5, 2.0, 3.0, 4.0, 8.0), ns=(500, 1000, 2000, 4000),
        das=(0.0, -0.01, 0.01), verbose=True):
    """跑完整套 V1–V4。返回 (v1_ok, rows, summary, checks)。"""
    v1 = v1_bruteforce(verbose=verbose)
    rows = v2_v3_scan(cs=cs, ns=ns, das=das, verbose=verbose)
    summary, checks = analyze(rows, verbose=verbose)
    return v1, rows, summary, checks

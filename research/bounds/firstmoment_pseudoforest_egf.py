# -*- coding: utf-8 -*-
"""第 6 轮 · 定理 E 的关键数值检验：伪森林与森林的一阶矩指数是否同率。

## 要检验的命题
设 A_k(x) = Σ_{F 伪森林, |V(F)|=k} x^{|E(F)|}, A^f_k(x) 为森林版。指数率
    s_n(α) = (1/n) ln E[# 诱导(伪)森林 of size αn],  n = k/α
定理 E 的解析部分断言
    s_n^{pseudo}(α) - s_n^{forest}(α) = (1/4)·ln k / n + O(1/n)  →  0,
且两者同趋于 g(α) = H(α) - cα²/2 + α ln(cα) + 1/(2c)。

机制：树分量按 x^{|V|-1} 加权 → EGF 指数上是 T_ur(v)/x；单环分量按 x^{|V|}
加权 → 指数上是 C(v)（**不除 x**）。C(v) 在 v=1/e 处只是对数发散
(C ~ -(1/4)ln(2(1-ev)))，exp(C) ~ (2(1-ev))^{-1/4} 只是代数发散，故系数只多
一个 k^{1/4} 的多项式因子 —— 指数率不变。

## 检验项
  V1  k ≤ 5 暴力枚举全部边子集 ↔ 伪森林 EGF 递推（机器精度）
  V2  固定 (c, α)，n 递增：s_pseudo - s_forest 是否按 (1/4)ln k / n 衰减到 0
  V3  两者是否同趋于 g(α)（从下方，因 Cauchy 界是上界）
  V4  s_pseudo ≥ s_forest 处处成立（森林是伪森林的特例，违反即实现有误）

[2026-08-31 第七轮整理] 本体已下沉到 `decycling.theoremE`（与定理 B 的
`decycling.theoremB` 对称），本文件保留为第 6 轮的调用入口与推导留档。
下沉时逐位比对：V1 结论相同、6 行扫描数据 max|Δ| = 0.0、checks 与 summary
完全相同，见 `logs/merge_verify_theoremE_20260831.json`。
生产管线 `pipelines/verify_pseudoforest.py` 现直接调用核心库，不再反向依赖
`research/`（原 `pipelines → solve` 的分层倒挂已消除）。

用法：python research/bounds/firstmoment_pseudoforest_egf.py [nmax=4000]
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import theoremE as te           # noqa: E402
from decycling.paths import out as _out        # noqa: E402

KNOWN_PSEUDO_TOTALS = te.KNOWN_PSEUDO_TOTALS


def v1_bruteforce(kmax=5, xs=(0.1, 1.0, 3.7), verbose=True):
    """V1: 暴力枚举 vs 伪森林 EGF 递推。[已下沉] decycling.theoremE"""
    return te.v1_bruteforce(kmax=kmax, xs=xs, verbose=verbose)


def exponent_pair(c, alpha, n, lc_cache):
    """返回 (s_forest, s_pseudo) 在 (c, α, n) 处的精确指数。[已下沉]"""
    return te.exponent_pair(c, alpha, n, lc_cache)


def v2_v3_scan(cs=(1.5, 2.0, 3.0, 4.0, 8.0), ns=(500, 1000, 2000, 4000),
               das=(0.0, -0.01, 0.01), verbose=True):
    """V2/V3/V4: 指数对照。[已下沉] decycling.theoremE"""
    return te.v2_v3_scan(cs=cs, ns=ns, das=das, verbose=verbose)


def analyze(rows, verbose=True):
    """汇总判据。[已下沉] decycling.theoremE"""
    return te.analyze(rows, verbose=verbose)


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    nmax = int(float(args.get("nmax", 4000)))
    nmin = int(float(args.get("nmin", 0)))
    cs = tuple(float(x) for x in args.get("cs", "1.5,2,3,4,8").split(","))
    das = tuple(float(x) for x in args.get("das", "0,-0.01,0.01").split(","))
    ns = tuple(n for n in (500, 1000, 2000, 4000, 8000, 16000)
               if nmin <= n <= nmax)
    t0 = time.time()
    v1, rows, summary, checks = te.run(cs=cs, ns=ns, das=das)
    out = _out("firstmoment", "pseudoforest_first_moment.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(dict(v1_ok=bool(v1), summary=summary, checks=checks,
                       rows=rows), fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {out}   ({time.time() - t0:.0f}s total)")


if __name__ == "__main__":
    main()

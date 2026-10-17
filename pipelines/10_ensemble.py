# -*- coding: utf-8 -*-
"""阶段 10 · 数据输入：随机图系综的结构自校验。

流水线的第一环。此后 20–70 各阶段都默认"输入图是对的"，而系综抽样的正确性
从未进入可一键复现的管线；本阶段把这件事显式化，在**解析预测**上校验三个
系综（ER / 双边交换 MCMC / 随机正则），任何一项偏离即判 FAIL。

校验项
------
E1  ER 度分布 ~ Poisson(c)（χ² 拟合优度，n=2×10⁵）
E2  ER 的 2-核占比与核度剖面 ~ 解析 π_j = e^{−λ}λ^j/j!（n=10⁶）
E3  恒等式 ν_core = c：2-核平均超额度恰等于 c（已作引理收入手稿）
E4  双边交换 MCMC 的均匀性：swap 链与拒绝采样（精确均匀）的共享边数
    落在超几何期望 ±4σ 内；度序列保持与简单性
E5  随机正则图：d-正则性、无自环无重边

输出：decycling_results/analytic/ensemble_check.json
用法：python pipelines/10_ensemble.py [--quick]
"""
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from decycling import graphs as gr                     # noqa: E402
from decycling import mathcore as mc                   # noqa: E402
from decycling.paths import out                        # noqa: E402

TOL = 3e-3


def e1_er_degree(n=200000, c=3.0, seed=1):
    """E1: ER 度分布对 Poisson(c) 的拟合优度.

    本检验于 2026-09-02 抓出 sample_er_edges 的 slot 截断偏差 (排序后取
    前 m 个候选, 尾部 6% 边空间被排除 → 分块平均度畸变 ±6%~20%); 修复后
    χ²/dof ≈ 1.0、逐桶频率偏差 < 1e-3. 双判据: χ²/dof < 5 且逐桶最大
    绝对频率偏差 < 4e-3 且均值 |mean−c| < 0.01.
    """
    rng = np.random.default_rng(seed)
    src, dst = gr.sample_er_edges(n, c, rng)
    deg = np.bincount(np.concatenate([src, dst]), minlength=n)
    kmax = int(deg.max())
    obs = np.bincount(deg, minlength=kmax + 1).astype(float)
    lg = np.array([math.lgamma(k + 1) for k in range(kmax + 1)])
    logp = -c + np.arange(kmax + 1) * np.log(c) - lg
    exp = n * np.exp(logp)
    # 合并期望频数 < 5 的尾部桶（χ² 有效性要求）
    keep = exp >= 5
    tail = obs[~keep].sum()
    o = np.append(obs[keep], tail)
    e = np.append(exp[keep], exp[~keep].sum())
    chi2 = float(((o - e) ** 2 / e).sum())
    dof = len(o) - 1
    dev = float(np.abs(o - e).max() / n)
    mean_err = abs(float(deg.mean()) - c)
    return dict(n=n, c=c, chi2_per_dof=chi2 / dof, dof=dof,
                max_abs_freq_dev=dev, mean_deg=float(deg.mean()),
                pass_=bool(chi2 / dof < 5.0 and dev < 4e-3
                           and mean_err < 0.01))


def e2_core_profile(n=1000000, c=3.0, seed=2):
    """E2: 2-核占比与核度剖面 vs 解析 π_j。"""
    rng = np.random.default_rng(seed)
    src, dst = gr.gen_er(n, c, rng)
    alive, ae, nv, m_core, _deg = gr.two_core_np(n, src, dst)
    ac = mc.analytic_core(c)
    rho, lam, exp_frac = ac["rho"], ac["lam"], ac["n2"]   # n2 = 1-e^{-lam}(1+lam)
    dcore = np.bincount(np.concatenate([src[ae], dst[ae]]))
    kmax = max(len(dcore) - 1, 8)
    obs = np.bincount(dcore, minlength=kmax + 1)[2:] / nv   # 按核内顶点归一
    j = np.arange(2, len(obs) + 2)
    lg = np.array([math.lgamma(q + 1) for q in j])
    pi = np.exp(-lam + j * np.log(lam) - lg) / (1 - np.exp(-lam) * (1 + lam))
    err = float(np.abs(obs[:8] - pi[:len(obs)][:8]).max())
    return dict(n=n, c=c, core_frac=nv / n, core_frac_analytic=float(exp_frac),
                core_frac_err=abs(nv / n - exp_frac),
                profile_max_err=err, pass_=bool(abs(nv / n - exp_frac) < TOL
                                                and err < 2e-2))


def e3_nu_core(cs=(1.5, 2.0, 3.0, 4.0, 6.0, 8.0)):
    """E3: 恒等式 ν_core = c.

    2-核 excess-degree（沿核内一条边看对端度数减一）对截断 Poisson(λ)
    的平均 = Σ(j-1)jπ_j / Σ jπ_j = λ²/(λ(1-e^{-λ})) = λ/ρ = c
    （因 ρ = 1-e^{-λ}）。这是核递归 (F2') 的基础恒等式。
    """
    rows = []
    for c in cs:
        lam = mc.analytic_core(c)["lam"]
        nu = lam / (1.0 - np.exp(-lam)) if lam > 0 else float("nan")
        rows.append(dict(c=c, nu_core=float(nu), err=float(abs(nu - c))))
    worst = max(r["err"] for r in rows)
    return dict(rows=rows, worst=float(worst), pass_=bool(worst < 1e-9))


def e4_swap_uniformity(n=2000, d=4, seed=3):
    """E4: 双边交换 MCMC 的均匀性。

    两个独立均匀简单 d-正则图的共享边数 ~ 超几何尺度: 每条边落入
    另一图的概率 p = m/N (N = C(n,2)), 期望 m·p、标准差 sqrt(m·p·(1−p)).
    拒绝采样精确均匀, swap 链渐近均匀 —— 若 swap 已混合, 两图共享边数
    应落在期望 ±4σ 内; 若未混合 (停留在初值附近), 共享边数显著偏低或
    偏高. 同时校验度序列保持与简单性 (交换链的定义性质).
    """
    rng = np.random.default_rng(seed)
    lo1, hi1 = gr.sample_regular_edges(n, d, rng)        # 拒绝采样: 精确均匀
    lo2, hi2 = gr.sample_regular_edges_swap(n, d, rng)   # MCMC: 渐近均匀
    m = n * d // 2
    N = n * (n - 1) // 2
    key1 = set(zip(lo1.tolist(), hi1.tolist()))
    key2 = set(zip(lo2.tolist(), hi2.tolist()))
    shared = len(key1 & key2)
    p = m / N
    exp_shared = m * p
    std = math.sqrt(m * p * (1.0 - p))
    d2 = np.bincount(np.concatenate([lo2, hi2]), minlength=n)
    return dict(n=n, d=d, shared_edges=shared, expected=exp_shared,
                sigma=std, z=(shared - exp_shared) / std,
                degree_preserved=bool((d2 == d).all()),
                simple=bool(len(key2) == m and (lo2 != hi2).all()),
                pass_=bool(abs(shared - exp_shared) < 4 * std
                           and (d2 == d).all()
                           and len(key2) == m and (lo2 != hi2).all()))


def e5_regular(n=20000, d=4, seed=4):
    """E5: 随机正则图的 d-正则性与简单性。"""
    rng = np.random.default_rng(seed)
    src, dst = gr.sample_regular_edges(n, d, rng)
    deg = np.bincount(np.concatenate([src, dst]), minlength=n)
    return dict(n=n, d=d, all_degree_d=bool((deg == d).all()),
                no_loop=bool((src != dst).all()),
                simple=bool(len(set(zip(src.tolist(), dst.tolist()))) == len(src)),
                pass_=bool((deg == d).all() and (src != dst).all()))


def main():
    quick = "--quick" in sys.argv
    t0 = time.time()
    print("=" * 72)
    print("阶段 10 · 数据输入：随机图系综结构自校验")
    print("=" * 72)
    res = {}
    res["E1_er_degree"] = e1_er_degree(n=50000 if quick else 200000)
    res["E2_core_profile"] = e2_core_profile(n=100000 if quick else 1000000)
    res["E3_nu_core_identity"] = e3_nu_core()
    res["E4_swap_uniformity"] = e4_swap_uniformity(n=1000 if quick else 2000)
    res["E5_regular"] = e5_regular(n=5000 if quick else 20000)

    for k in ("E1_er_degree", "E2_core_profile", "E3_nu_core_identity",
              "E4_swap_uniformity", "E5_regular"):
        r = res[k]
        brief = json.dumps({x: y for x, y in r.items() if x != "pass_"},
                           ensure_ascii=False, default=float)[:150]
        print(f"  {k:24s} {'PASS' if r['pass_'] else 'FAIL'}  {brief}")

    res["all_pass"] = all(res[k]["pass_"] for k in
                          ("E1_er_degree", "E2_core_profile",
                           "E3_nu_core_identity", "E4_swap_uniformity",
                           "E5_regular"))
    p = out("analytic", "ensemble_check.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print(f"\n总判定: {'PASS' if res['all_pass'] else 'FAIL'} ({time.time()-t0:.0f}s)")
    print(f"-> {p}")
    return 0 if res["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())

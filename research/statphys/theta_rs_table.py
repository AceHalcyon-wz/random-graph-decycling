# -*- coding: utf-8 -*-
"""第十六轮 · R16-D: 修正口径下的 θ_RS(c) 定表（熵危机 + 零温极限双口径）。

## 口径（本轮确立，取代第 8/9 轮）
RS 支必须用**无阻尼或分布级阻尼**的种群动力学（逐指标混合会扭曲分布，
见 rs_audit.py）。θ_RS(c) = e(β*)，β* 为熵危机点 s(β*) = 0；
s(β) 在 β→∞ 不下降到 0 的 c（1.5、2）退化为零温极限 e_∞。

## 自检锚点（四条独立证据支撑本口径）
1. d=3 校准：种群动力学与真图实例 BP 逐位一致，且 e(β)→0.25（精确值）。
2. c=3/4：零温 min-sum (y=0) 与 β→∞ 外推一致（0.1348 / 0.2129）。
3. 实例 BP（n=8000）在 β=4/8 与种群动力学差 ≤0.006（有限 n 量级）。
4. c=10 熵危机值 0.4832 —— **复现论文 (Qin–Zeng–Zhou 2016) 的锚点 0.483**，
   此前因阻尼 bug 三轮无法复现。

## 附带实验：零温 min-sum 的多不动点（c ≥ 6 的坍缩）
min-sum (y=0) 在 c ≥ 6 从随机初值出发给出 0.273/0.209（远低于正确的
0.333/0.418）—— 与"全占据伪态 (γ,ρ)=(1,0)（e=0）"同族的低能伪分支。
本脚本用**大 β BP 退火初值** γ=−ln q0/β, ρ=−ln qR/β 重启 min-sum，
检验是否回到玻璃态支（多不动点假说的直接检验）。

用法: python research/statphys/theta_rs_table.py [--quick]
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import cavity as CV   # noqa: E402

OUT = _out("cavity", "theta_rs_v1.json")

# (ℓ_new, u_∞, SA)  —— 来自 firstmoment/alpha_d_table.json 与 SA 证书
REF = {1.5: (0.011416, 0.013504, 0.0139),
       2.0: (0.043677, 0.050792, 0.0520),
       3.0: (0.129936, 0.140724, 0.1408),
       4.0: (0.206200, 0.222195, 0.2210),
       6.0: (0.315038, 0.347305, 0.3429),
       8.0: (0.398350, 0.435973, 0.4286),
       10.0: (0.461618, 0.501836, 0.5000)}


def popdyn_correct(model, beta, N=65536, relax=400, meas=60, seed=0,
                   dkeep=0.0, init=None):
    """分布级阻尼的有限 β RS 种群动力学（与 rs_branch.py 同式）。"""
    rng = np.random.default_rng(seed)
    cfg = CV._model_cfg(model)
    if init is None:
        q0 = rng.uniform(0.2, 0.8, N)
        qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
    else:
        q0, qR = init[0].copy(), init[1].copy()

    def sweep(d):
        nonlocal q0, qR
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, k)
        n0, nR = CV.bp_update(flat, k, starts, q0, qR, N, beta)
        if d > 0.0:
            keep = rng.random(N) < d
            n0 = np.where(keep, q0, n0)
            nR = np.where(keep, qR, nR)
        q0, qR = n0, nR

    for _ in range(relax):
        sweep(dkeep)
    M = 65536
    pv = pe = ev = 0.0
    for _ in range(meas):
        sweep(dkeep)
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, dv)
        w0, wR, wX = CV._bp_terms(flat, dv, starts, q0, qR, M, beta)
        z = np.maximum(w0 + wR + wX, 1e-300)
        pv += float(np.log(z).mean())
        ev += float((w0 / z).mean())
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        pe += float(CV.bp_edge_measure(q0[i1], qR[i1], q0[i2],
                                       qR[i2]).mean())
    phi = pv / meas - cfg["edgefac"] * pe / meas
    e = ev / meas
    return dict(e=e, s=phi + beta * e, phi=phi, q0=q0, qR=qR, beta=beta)


def job_theta(c):
    """定位 s(β)=0 的熵危机点并给出 θ_RS = e(β*)。"""
    N = 262144
    # 粗扫定位符号变化区间
    betas = [2.0, 4.0, 6.0, 8.0, 10.0, 13.0, 16.0, 20.0, 26.0, 34.0, 44.0]
    vals = []
    for b in betas:
        r = popdyn_correct(("er", c), b, N=N, relax=400, meas=50, seed=101)
        vals.append((b, r["e"], r["s"]))
        if r["s"] < 0:
            break
    theta, bstar, tail = None, None, None
    for (b0, e0, s0), (b1, e1, s1) in zip(vals, vals[1:]):
        if s0 > 0 >= s1:
            lo, hi = b0, b1
            for _ in range(6):          # 二分到 Δβ ≈ (b1-b0)/64
                bm = 0.5 * (lo + hi)
                r = popdyn_correct(("er", c), bm, N=N, relax=450, meas=50,
                                   seed=202)
                if r["s"] > 0:
                    lo, e0 = bm, r["e"]
                else:
                    hi, e1 = bm, r["e"]
            bstar = 0.5 * (lo + hi)
            r = popdyn_correct(("er", c), bstar, N=N, relax=600, meas=80,
                               seed=303)
            theta, tail = r["e"], r["s"]
            break
    if theta is None:                    # 无熵危机: 取最大 β 的外推
        bmax = vals[-1][0]
        r = popdyn_correct(("er", c), bmax, N=N, relax=600, meas=80, seed=303)
        theta, bstar, tail = r["e"], float(bmax), r["s"]
    return dict(c=c, theta_rs=theta, beta_star=bstar, s_tail=tail,
                scan=[dict(beta=float(b), e=float(e), s=float(s))
                      for b, e, s in vals])


def job_minsum_anneal(arg):
    """min-sum (y=0): 随机初值 vs 大 β BP 退火初值（多不动点检验）。"""
    c, mode, seed = arg
    N = 65536
    if mode == "cold":
        init = None
    else:
        r = popdyn_correct(("er", c), 16.0, N=N, relax=400, meas=20,
                           seed=seed)
        q0 = np.maximum(r["q0"], 1e-300)
        qR = np.maximum(r["qR"], 1e-300)
        gam = -np.log(q0) / 16.0
        rho = -np.log(qR) / 16.0
        rho = np.minimum(rho, gam + 5.0)      # 防 rho=inf
        init = (np.clip(gam, 0.0, 1.0), np.clip(rho, 0.0, 20.0))
    out = CV.popdyn(("er", c), y=0.0, N=N, relax=800, meas=80, seed=seed,
                    init=init)
    return dict(c=c, mode=mode, seed=seed, e=out["e"],
                mean_gamma=out["mean_gamma"])


def main():
    quick = "--quick" in sys.argv
    cs = [3.0, 10.0] if quick else [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    res = {}

    print("=" * 78)
    print("(1) θ_RS 定表（熵危机口径, N=262144, 二分至 Δβ/64）")
    with ProcessPoolExecutor(max_workers=7) as ex:
        rows = list(ex.map(job_theta, cs))
    res["theta"] = rows
    print(f"{'c':>5}{'beta*':>9}{'theta_RS':>11}{'s(beta*)':>10}"
          f"{'l_new':>9}{'u_inf':>9}{'SA':>9}{'窗口内':>8}")
    for r in rows:
        ref = REF[r["c"]]
        inside = "YES" if ref[0] <= r["theta_rs"] <= ref[1] else "NO"
        print(f"{r['c']:>5}{r['beta_star']:>9.2f}{r['theta_rs']:>11.5f}"
              f"{r['s_tail']:>10.5f}{ref[0]:>9.5f}{ref[1]:>9.5f}"
              f"{ref[2]:>9.4f}{inside:>8}")

    print("=" * 78)
    print("(2) 零温 min-sum 多不动点检验（随机初值 vs β=16 BP 退火初值）")
    jobs = [(c, m, 7) for c in cs for m in ("cold", "warm")]
    with ProcessPoolExecutor(max_workers=8) as ex:
        ms = list(ex.map(job_minsum_anneal, jobs))
    res["minsum"] = ms
    agg = {}
    for r in ms:
        agg.setdefault((r["c"], r["mode"]), r["e"])
    print(f"{'c':>5}{'min-sum 冷':>12}{'min-sum 退火':>13}"
          f"{'θ_RS':>10}{'判读':>16}")
    for c in cs:
        tc = next(r for r in rows if r["c"] == c)["theta_rs"]
        a, b = agg[(c, "cold")], agg[(c, "warm")]
        verdict = "一致" if abs(a - b) < 3e-3 else ("退火救回" if abs(b - tc)
                                                  < abs(a - tc) else "均偏离")
        print(f"{c:>5}{a:>12.5f}{b:>13.5f}{tc:>10.5f}{verdict:>16}")

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print(f"\n-> {OUT}")


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"total {time.time()-t0:.1f}s")

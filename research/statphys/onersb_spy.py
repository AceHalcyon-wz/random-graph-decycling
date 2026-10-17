# -*- coding: utf-8 -*-
"""第十六轮 · R16-C: 零温 1RSB (SP(y)) 的种群退化诊断与修复。

## 背景
第 4 轮的 SP(y) 扫描 (decycling_results/cavity/cavity_theta.json) 给出 c=3 处
    y=0.5 f=0.0909  y=1 f=0.0511  y=2 f=-0.0051  y=8 g=0.0026
能量密度 f 下降到负数并趋 0 —— 不是物理, 是**种群退化**: 重要抽样
e^{yγ'} 把种群压到少数粒子上, 世代更替后坍缩为伪不动点 (γ,ρ)=(1,0)
(该不动点上 f̂_i=0、f̂_ij=0, 故 f=g=0)。cavity.popdyn 的 docstring 已
记录此现象并给出解药 np_mul (= 论文的 N_p): 每轮生成 N·np_mul 个候选
再按权重回抽 N 个。第 4 轮扫描用的是 np_mul=1, 故失效。

## 本脚本
1. 对 c=3 扫描 (y, np_mul) 网格, 记录 f, g, Σ, 以及**有效样本量**
   ESS = 1/Σw_i² (归一化权重), 判定种群是否退化 (ESS/N < 1%)。
2. 用有限 β 1RSB (Parisi 参数 m, y = βm) 在中等 β 上交叉校验 SP(y)
   的符号约定 —— 有限 β 的重加权权重是 z^m, 约定无歧义。
3. 输出物理判据: Σ(y) 应在 y ≤ y* 为正、y ≥ y* 为 0; f(y) 应从
   f(0)=e_RS(零温 RS) 单调降到平台 θ_1RSB。

用法: python research/statphys/onersb_spy.py [--quick]
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from decycling import cavity as CV   # noqa: E402
from decycling.paths import out as _out  # noqa: E402

OUT = _out("cavity", "onersb_spy.json")


# ---------------------------------------------------------------------------
# SP(y) 带 ESS 诊断
# ---------------------------------------------------------------------------

def sp_y(model, y, N=32768, np_mul=16, relax=300, meas=60, seed=0,
         init=None):
    """能量型 SP(y) 种群动力学 + 有效样本量诊断。

    与 cavity.popdyn 同式 (重加权 e^{yγ'} ∝ e^{-yW}, W=min(1,M,M-m*)
    为顶点的空腔能量位移 —— 由 z_{i→j} = e^{-βW} 与 z^m = e^{-yW} 推出,
    常数因子 e^{-y} 在重抽样中抵消), 额外返回 ESS 与末态权重分布。
    """
    rng = np.random.default_rng(seed)
    cfg = CV._model_cfg(model)
    if init is None:
        gam = rng.uniform(0.05, 0.95, N)
        rho = rng.uniform(0.0, 2.0, N)
    else:
        gam, rho = init[0].copy(), init[1].copy()
    ef = cfg["edgefac"]
    ess_hist = []

    def sweep():
        nonlocal gam, rho
        n_out = N * np_mul
        k = cfg["kfun"](n_out, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, k)
        g2, r2, _ = CV.ms_update(flat, k, starts, gam, rho, n_out)
        w = np.exp(y * (g2 - g2.max()))
        s = w.sum()
        if not np.isfinite(s) or s <= 0:
            idx = rng.integers(0, n_out, N)
            ess = 1.0
        else:
            p = w / s
            ess = float(1.0 / np.sum(p * p))
            cs = np.cumsum(p)
            idx = np.searchsorted(cs, rng.random(N), side="right")
            np.clip(idx, 0, n_out - 1, out=idx)
        gam, rho = g2[idx], r2[idx]
        ess_hist.append(ess)

    for _ in range(relax):
        sweep()
    M = 65536
    sv = svf = se = sef = 0.0
    for _ in range(meas):
        sweep()
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, dv)
        fv = CV.fhat_vertex(flat, dv, starts, gam, rho, M)
        wv = np.exp(-y * fv)
        sv += float(wv.mean())
        svf += float((fv * wv).mean())
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        fe = CV.fhat_edge(gam[i1], rho[i1], gam[i2], rho[i2])
        we = np.exp(-y * fe)
        se += float(we.mean())
        sef += float((fe * we).mean())
    sv /= meas
    svf /= meas
    se /= meas
    sef /= meas
    if y > 0:
        g = -(np.log(sv) - ef * np.log(se)) / y
        f = svf / sv - ef * sef / se
        sigma = y * (f - g)
    else:
        f = svf - ef * sef
        g, sigma = f, 0.0
    return dict(y=y, f=f, g=g, sigma=sigma, np_mul=np_mul,
                ess_med=float(np.median(ess_hist[-50:])),
                ess_frac=float(np.median(ess_hist[-50:]) / (N * np_mul)),
                mean_gamma=float(gam.mean()), gam=gam, rho=rho)


# ---------------------------------------------------------------------------
# 有限 β 1RSB (Parisi 参数 m): 重加权权重 z^m, 约定无歧义
# ---------------------------------------------------------------------------

def rsb_finite_beta(model, beta, m, N=32768, np_mul=16, relax=300, meas=60,
                    seed=0, init=None):
    """有限 β 1RSB 种群动力学。

    每轮生成 N·np_mul 个候选消息, 按 z_cav^m 重抽样回 N 个 (z_cav 为
    空腔配分函数 w0+wR+wX)。测量:
        Psi/N = ln<z_i^m> - (c/2) ln<z_ij^m>        (1RSB Bethe)
        Phi   = -Psi/(N·y),  y = beta·m
        e     = <(w0/z_i)·z_i^m>/<z_i^m>            (重加权能量, 纯顶点项)
        Sigma = Psi/N + y·e
    m=1 且 RS 稳定时应还原 RS: Phi=Phi_RS, Sigma=s(beta)。
    """
    rng = np.random.default_rng(seed)
    cfg = CV._model_cfg(model)
    if init is None:
        q0 = rng.uniform(0.2, 0.8, N)
        qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
    else:
        q0, qR = init[0].copy(), init[1].copy()
    y = beta * m

    def sweep():
        nonlocal q0, qR
        n_out = N * np_mul
        k = cfg["kfun"](n_out, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, k)
        w0, wR, wX = CV._bp_terms(flat, k, starts, q0, qR, n_out, beta)
        n0 = w0 / np.maximum(w0 + wR + wX, 1e-300)
        nR = wR / np.maximum(w0 + wR + wX, 1e-300)
        zc = np.maximum(w0 + wR + wX, 1e-300)
        lw = m * np.log(zc)
        lw -= lw.max()
        w = np.exp(lw)
        s = w.sum()
        if not np.isfinite(s) or s <= 0:
            idx = rng.integers(0, n_out, N)
        else:
            p = w / s
            cs = np.cumsum(p)
            idx = np.searchsorted(cs, rng.random(N), side="right")
            np.clip(idx, 0, n_out - 1, out=idx)
        q0, qR = n0[idx], nR[idx]

    for _ in range(relax):
        sweep()
    M = 65536
    zv = zve = ze = 0.0
    for _ in range(meas):
        sweep()
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, dv)
        w0, wR, wX = CV._bp_terms(flat, dv, starts, q0, qR, M, beta)
        zi = np.maximum(w0 + wR + wX, 1e-300)
        zm = np.exp(m * np.log(zi))
        zv += float(zm.mean())
        zve += float(((w0 / zi) * zm).mean())
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        zij = CV.bp_edge_measure(q0[i1], qR[i1], q0[i2], qR[i2])
        ze += float(np.exp(m * zij).mean())
    zv /= meas
    zve /= meas
    ze /= meas
    psi = np.log(zv) - cfg["edgefac"] * np.log(ze)
    phi = -psi / y
    e = zve / zv
    return dict(beta=beta, m=m, y=y, phi=phi, e=e, sigma=psi + y * e,
                psi=psi, np_mul=np_mul, N=N)


def main():
    quick = "--quick" in sys.argv
    N = 16384 if quick else 32768
    res = {}

    # ---- (1) SP(y) × np_mul ----
    print("=" * 84)
    print("(1) 零温 SP(y): 种群退化诊断  (c=3, 参考 e_RS(零温)=0.13478)")
    print(f"{'y':>5}{'np_mul':>8}{'f':>10}{'g':>10}{'Sigma':>10}"
          f"{'ESS/候选':>12}{'<gamma>':>10}")
    ys = [0.25, 0.5, 1.0, 2.0, 4.0] if not quick else [0.5, 1.0, 2.0]
    muls = [1, 8, 32] if not quick else [1, 16]
    grid = []
    for y in ys:
        for nm in muls:
            r = sp_y(("er", 3.0), y, N=N, np_mul=nm, relax=250, meas=40,
                     seed=5)
            grid.append({k: r[k] for k in
                         ("y", "np_mul", "f", "g", "sigma", "ess_frac",
                          "mean_gamma")})
            print(f"{y:>5}{nm:>8}{r['f']:>10.5f}{r['g']:>10.5f}"
                  f"{r['sigma']:>10.5f}{r['ess_frac']:>12.2e}"
                  f"{r['mean_gamma']:>10.4f}")
    res["sp_y_grid"] = grid

    # ---- (2) 有限 β 1RSB 交叉校验 ----
    print("=" * 84)
    print("(2) 有限 β 1RSB (权重 z^m) 交叉校验  (c=3)")
    print(f"{'beta':>6}{'m':>7}{'y':>7}{'Phi':>10}{'e':>10}{'Sigma':>10}"
          f"{'RS e':>10}{'RS s':>10}")
    from research.statphys.rs_branch import popdyn_correct
    rows = []
    for beta in (4.0, 8.0):
        rs = popdyn_correct(("er", 3.0), beta, N=N, relax=300, meas=40,
                            seed=5, dkeep=0.0)
        for m in (1.0, 0.6, 0.3):
            r = rsb_finite_beta(("er", 3.0), beta, m, N=N, np_mul=16,
                                relax=250, meas=40, seed=5)
            rows.append(dict(beta=beta, m=m, **{k: r[k] for k in
                                                ("y", "phi", "e", "sigma")},
                             rs_e=rs["e"], rs_s=rs["s"]))
            print(f"{beta:>6}{m:>7.2f}{r['y']:>7.2f}{r['phi']:>10.5f}"
                  f"{r['e']:>10.5f}{r['sigma']:>10.5f}{rs['e']:>10.5f}"
                  f"{rs['s']:>10.5f}")
    res["rsb_finite_beta"] = rows

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print(f"\n-> {OUT}")


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"total {time.time()-t0:.1f}s")

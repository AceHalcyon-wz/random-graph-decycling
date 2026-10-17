# -*- coding: utf-8 -*-
"""第十六轮 · R16-A: RS 支口径审计（种群动力学 vs 实例 BP vs min-sum）。

## 触发事实（第 15 轮末核查发现）
同一 c 处三个 RS 口径互斥，其中两个支撑着第 14/15 轮"θ_RS 被严格下界
证伪"的结论，故必须先裁决：

| 口径                          | c=3     | c=8     |
| --------------------------- | ------- | ------- |
| (a) 种群动力学 + 退火, 熵危机 θ_RS | 0.1150  | 0.3949  |
| (b) 零温 min-sum 种群 (y=0)    | 0.1349  | 0.2096  |
| (c) 实例 BP（真图, 收敛）β=8      | 0.1452  | 0.4291  |

(c) 在 β=8 仍在下降且 s>0；(a) 在 β≈5.5 处 s 已过零。(a) 与 (c) 在 β≤1.5
吻合、β≥2 起分歧到 0.03–0.06 —— 该量级与第 9 轮记录的"周期-2 翻转环均值
偏低 0.054"同量同号，指向 (a) 被翻转环污染。

## 裁决设计（三段，各自独立）
**T1 校准点（决定性）**：随机三正则图 φ/n = 0.25（外部精确值，项目既定
校准点）。比较 (a)(b)(c) 在 d=3 处随 β 的行为：谁的 β→∞ 极限命中 0.25。
**T2 环探测**：种群动力学逐 sweep 记录 ⟨q0⟩，检测周期-2 交替；并用
**分布级阻尼**（保留旧粒子比例 d，正确的混合语义 P ← (1-d)T[P] + dP，
而非逐指标线性混合——后者会把种群挤压成点质量）重跑，看是否收敛到别的值。
**T3 实例 BP 延伸**：把第 9 轮只到 β=8 的实例扫描延伸到 β=16/20，看
e(β) 是否稳定在 0.13–0.14（与 min-sum 一致）还是继续下坠（与 (a) 一致）。

用法: python research/statphys/rs_audit.py [--quick]
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import cavity as CV          # noqa: E402
from decycling import graphs as GR         # noqa: E402

OUT = _out("cavity", "rs_audit.json")


# ---------------------------------------------------------------------------
# 分布级阻尼的种群动力学（正确的混合语义）
# ---------------------------------------------------------------------------

def popdyn_mix(model, beta, N=65536, relax=400, meas=60, seed=0, dkeep=0.0,
               init=None, trace=0):
    """有限 β RS 种群动力学 + **分布级**阻尼。

    dkeep = d 时，每一轮保留 d·N 个旧粒子（原值），其余 (1-d)N 个由当前
    种群重新生成 —— 分布演化为 P ← (1-d)·T[P] + d·P，对特征值 μ 的乘数
    为 (1-d)μ + d，故 |μ| 的翻转模在 d > (|μ|-1)/(|μ|+1) 时被抑制。
    这与 cavity.popdyn 的逐指标线性混合（会把种群挤压成点质量）不同。

    trace>0: 返回最后 trace 轮每轮的 ⟨q0⟩（环探测）。
    """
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
    phi_v = phi_e = e_v = 0.0
    tr = []
    for _ in range(meas):
        sweep(dkeep)
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, dv)
        w0, wR, wX = CV._bp_terms(flat, dv, starts, q0, qR, M, beta)
        z = np.maximum(w0 + wR + wX, 1e-300)
        phi_v += float(np.log(z).mean())
        e_v += float((w0 / z).mean())
        if trace:
            tr.append(float((w0 / z).mean()))
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        phi_e += float(CV.bp_edge_measure(q0[i1], qR[i1], q0[i2],
                                          qR[i2]).mean())
    phi = phi_v / meas - cfg["edgefac"] * phi_e / meas
    e = e_v / meas
    return dict(phi=phi, e=e, s=phi + beta * e, beta=beta, dkeep=dkeep,
                q0=q0, qR=qR, N=N,
                trace=tr[-trace:] if trace else [], label=cfg["label"])


def ring_diag(trace):
    """环探测: 相邻轮差分的交替性。返回 (半振幅, 交替性指标, 均值)。"""
    t = np.asarray(trace, dtype=float)
    if t.size < 6:
        return None
    d = np.diff(t)
    amp = 0.5 * float(np.abs(d).mean())
    alter = float(np.mean(np.sign(d[:-1]) * np.sign(d[1:]) < 0)) \
        if d.size > 1 else 0.0
    return dict(amp=amp, alternation=alter, mean=float(t.mean()))


# ---------------------------------------------------------------------------
# 实例 BP
# ---------------------------------------------------------------------------

def instance_scan(c_or_d, betas, n=8000, seeds=(0, 1), damps=(0.3, 0.15),
                  iters=4000, regular=False):
    """真实图上的实例 BP 扫描（按 β 退火，每 β 独立收敛判定）。"""
    out = {}
    for sd in seeds:
        rng = np.random.default_rng(1234 + sd)
        if regular:
            d = int(c_or_d)
            u, v = GR.sample_regular_edges_swap(n, d, rng=rng)
            edgefac = d / 2.0
        else:
            c = float(c_or_d)
            u, v = GR.sample_er_edges(n, c, rng=rng)
            edgefac = c / 2.0
        g = CV.instance_bp_build(n, u, v)
        init = None
        for b in betas:
            conv, res = False, None
            for dp in damps:
                q0, qR, it, diff, conv = CV.instance_bp_run(
                    g, b, iters=iters, tol=1e-11, damp=dp, seed=sd,
                    init=None if dp == damps[0] else init)
                res = CV.instance_bp_measure(g, q0, qR, b, edgefac)
                if conv:
                    break
            init = (q0, qR)
            out[f"beta{b:g}"] = dict(seed=sd, beta=float(b), iters=int(it),
                                     diff=float(diff), converged=bool(conv),
                                     **{k: float(res[k]) for k in
                                        ("e", "phi", "s")})
    return out


# ---------------------------------------------------------------------------
# 主程序
# ---------------------------------------------------------------------------

def main():
    quick = "--quick" in sys.argv
    betas = [2.0, 4.0, 6.0, 8.0, 12.0, 16.0] if not quick else [4.0, 8.0]
    N = 32768 if quick else 65536
    report = {"betas": betas, "N": N}

    # ---- T1: d=3 校准点 (精确 0.25) ----
    print("=" * 74)
    print("T1  校准点 d=3 正则（精确 φ/n = 0.25）")
    print(f"{'beta':>6} | {'popdyn e':>10} {'s':>9} {'环amp':>8} "
          f"{'alt':>5} | {'d=0.5 e':>10} {'s':>9} | {'实例 e':>10} {'s':>9}")
    t1 = []
    for b in betas:
        r0 = popdyn_mix(("rr", 3), b, N=N, relax=300, meas=40, seed=7,
                        dkeep=0.0, trace=12)
        r5 = popdyn_mix(("rr", 3), b, N=N, relax=300, meas=40, seed=7,
                        dkeep=0.5, trace=12)
        inst = instance_scan(3, [b], n=4000, seeds=(0,), regular=True)
        ei = inst[f"beta{b:g}"]["e"]
        si = inst[f"beta{b:g}"]["s"]
        rd = ring_diag(r0["trace"])
        print(f"{b:>6.1f} | {r0['e']:>10.5f} {r0['s']:>9.5f} "
              f"{rd['amp']:>8.5f} {rd['alternation']:>5.2f} | "
              f"{r5['e']:>10.5f} {r5['s']:>9.5f} | {ei:>10.5f} {si:>9.5f}")
        t1.append(dict(beta=b, popdyn_e=r0["e"], popdyn_s=r0["s"],
                       ring=rd, damped_e=r5["e"], damped_s=r5["s"],
                       inst_e=ei, inst_s=si))
    report["t1_rr3"] = t1

    # ---- T2: ER c=3 ----
    print("=" * 74)
    print("T2  ER c=3   (参考: l_new=0.12994  SA=0.1408  u_inf=0.14072  "
          "min-sum=0.13492)")
    print(f"{'beta':>6} | {'popdyn e':>10} {'s':>9} {'环amp':>8} "
          f"{'alt':>5} | {'d=0.5 e':>10} {'s':>9} | {'实例 e':>10} {'s':>9}")
    t2 = []
    for b in betas:
        r0 = popdyn_mix(("er", 3.0), b, N=N, relax=300, meas=40, seed=7,
                        dkeep=0.0, trace=12)
        r5 = popdyn_mix(("er", 3.0), b, N=N, relax=300, meas=40, seed=7,
                        dkeep=0.5, trace=12)
        inst = instance_scan(3.0, [b], n=8000, seeds=(0,))
        ei = inst[f"beta{b:g}"]["e"]
        si = inst[f"beta{b:g}"]["s"]
        rd = ring_diag(r0["trace"])
        print(f"{b:>6.1f} | {r0['e']:>10.5f} {r0['s']:>9.5f} "
              f"{rd['amp']:>8.5f} {rd['alternation']:>5.2f} | "
              f"{r5['e']:>10.5f} {r5['s']:>9.5f} | {ei:>10.5f} {si:>9.5f}")
        t2.append(dict(beta=b, popdyn_e=r0["e"], popdyn_s=r0["s"],
                       ring=rd, damped_e=r5["e"], damped_s=r5["s"],
                       inst_e=ei, inst_s=si))
    report["t2_er3"] = t2

    # ---- T3: min-sum (y=0) 多种子稳定性 ----
    print("=" * 74)
    print("T3  零温 min-sum (y=0) 种群: 种子/初值稳定性")
    t3 = []
    for c in ((3.0, 8.0) if not quick else (3.0,)):
        vals = []
        for sd in (0, 1, 2):
            r = CV.popdyn(("er", c), y=0.0, N=N, relax=600, meas=60,
                          seed=sd)
            vals.append(r["e"])
        print(f"  c={c}: e = " + " ".join(f"{v:.5f}" for v in vals)
              + f"   spread={max(vals)-min(vals):.2e}")
        t3.append(dict(c=c, vals=vals, spread=max(vals) - min(vals)))
    report["t3_minsum"] = t3

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=1, ensure_ascii=False, default=float)
    print(f"\n-> {OUT}")


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"total {time.time()-t0:.1f}s")

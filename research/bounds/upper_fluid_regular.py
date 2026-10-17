# -*- coding: utf-8 -*-
"""第 174 轮 · 定理 D** 流体 ODE 移植到正则图：u_reg(d) 严格 whp 上界。

## 机制（F9 正则图侧的上界）
定理 D** 的连续流体删除（每步删当前最高核度 + 免费剥叶）的**控制方程只依赖
"当前剖面是配置模型"**（F2′ 核递归：配置模型的 2-核连同度序列仍是配置模型），
对 ER 与正则图同样成立。区别只在**初始核度剖面**：

  * ER:   G(n,c/n) 的 2-核度剖面 = Poisson(λ) 截断 k≥2（λ=cρ）。
  * 正则: d-正则图的 2-核 = 全图（d≥4>1 无剥叶），初始剖面 = δ_d 点质量。

删去质量 dt 后，δ_d 经二项稀疏退化为 d−Binom(d,θ) 的**分布**，随后的按度删除
（度阈值）不再是"均匀删除"——它自适应地削峰，叠加剥叶级联。故定理 D** 的
"度全同 ⟹ 度阈值删除退化"这一旧判断**不成立**：退化的只是**第一步**（度全同，
首删均匀），后续动力学与 ER 同构。

## 校准与对照
  * d=3: 精确值 φ=⌈(n+2)/4⌉ ⟹ φ/n→1/4=0.25（唯一外部精确锚点，不进证明链）。
  * 下界 b(d)（一阶矩，finiten/regular_firstmoment_b.json）。
  * SA 上界（d=4: 0.3464, d=6: 0.4608）；文献 B(d)（Feng-Zhou 2021 微分方程）。

用法: python research/bounds/upper_fluid_regular.py
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out          # noqa: E402
from decycling import mathcore as mc             # noqa: E402

OUT = _out("analytic", "regular_fluid_ubound.json")
K = mc.KMAX
IDX = np.arange(K + 1, dtype=float)


def u_fluid_reg(d, rel=1e-4, tol=1e-14, floor=1e-14, dt0=1.0,
                max_steps=5_000_000, policy="top"):
    """定理 D** 流体上界移植到 d-正则图：初始剖面 δ_d。

    控制方程与 `mathcore.u_fluid` 逐字相同（dmu_k/dt = −1[k=J] − (J/(S(1−β)))G_k），
    仅初始条件从 Poisson 核剖面换成 δ_d 点质量。
    """
    mu = np.zeros(K + 1)
    mu[d] = 1.0
    M = float(mu.sum())
    cost = 0.0
    steps = 0
    crit = None
    for _ in range(max_steps):
        if M <= tol:
            break
        S = float(np.dot(IDX, mu))
        if S <= 1e-300:
            break
        beta = 2.0 * mu[2] / S
        if beta >= 1.0 - 1e-12:
            crit = dict(cost=cost, M=M, beta=beta)
            break
        nz = np.nonzero(mu[2:] > floor)[0]
        if len(nz) == 0:
            break
        J = int(nz[-1] + 2) if policy == "top" else int(nz[0] + 2)
        rate = J / (S * (1.0 - beta))
        G = IDX * mu
        G[:-1] -= IDX[1:] * mu[1:]
        dmu = -rate * G
        dmu[J] -= 1.0
        dmu[:2] = 0.0
        dM = -(1.0 + J * beta / (1.0 - beta))
        dt_sw = mu[J] / (-dmu[J]) if dmu[J] < 0 else np.inf
        dt_rel = rel * M / (-dM) if dM < 0 else np.inf
        dt = min(dt0, dt_sw, dt_rel)
        if not np.isfinite(dt) or dt <= 0:
            break
        mu += dt * dmu
        mu[:2] = 0.0
        mu[mu < floor] = 0.0
        mu[mu < 0] = 0.0
        cost += dt
        steps += 1
        M = float(mu.sum())
    return cost, dict(steps=steps, M_final=M, critical=crit)


def u_fluid_reg_extrap(d, rels=(2e-4, 1e-4), **kw):
    """一阶 Richardson 外推（步长比 0.5，与 u_fluid_extrap 同协议）。"""
    v1, _ = u_fluid_reg(d, rel=rels[0], **kw)
    v2, _ = u_fluid_reg(d, rel=rels[1], **kw)
    return v2 + (v2 - v1)


# 对照（下界一阶矩 b(d)；SA 上界；文献 B(d) Feng-Zhou 2021）
B_FIRST = {3: 0.25, 4: 0.33389, 6: 0.42389, 8: 0.49389, 10: 0.5450}
B_SA = {3: 0.2501, 4: 0.3464, 6: 0.4608}
B_LIT = {4: 0.379, 5: 0.451, 6: 0.504, 8: 0.580, 10: 0.633}


def main():
    print(f"{'d':>4}{'u_reg(流体)':>13}{'b(一阶矩)':>11}{'SA':>8}{'B(d)文献':>9}{'Δ_u-b':>9}")
    rows = {}
    for d in (3, 4, 6, 8, 10):
        u = u_fluid_reg_extrap(d)
        rows[d] = u
        bf = B_FIRST[d]
        sa = B_SA.get(d, float("nan"))
        bl = B_LIT.get(d, float("nan"))
        print(f"{d:>4}{u:>13.5f}{bf:>11.5f}{sa:>8.4f}{bl:>9.3f}{u-bf:>+9.5f}")
    rows["meta"] = dict(calib_d3_target=0.25, sa=B_SA, literature=B_LIT,
                        firstmoment=B_FIRST,
                        note="定理 D** 流体上界移植正则图；d=3 校准锚点 0.25")
    with open(OUT, "w", encoding="utf-8") as f:
        import json
        json.dump(rows, f, indent=1, ensure_ascii=False)
    d3 = rows[3]
    print(f"\nd=3 校准: u_reg(3)={d3:.5f} vs 精确 0.25 "
          f"(差 {d3-0.25:+.5f}) {'PASS' if abs(d3-0.25) < 0.01 else 'CHECK'}")
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()

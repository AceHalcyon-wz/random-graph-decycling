# -*- coding: utf-8 -*-
"""第 11 轮 R11-C（承接第 10 轮 R10-C）· GW 树边界不敏感性数值测定。

问题（客观方法 / F11 的支撑判据）：Poisson(c) GW 树上，根的去环决策对
深度 h 边界条件是否敏感？若两种极端边界下根消息之差随 h 指数衰减，
则边界不敏感（支撑 Aldous-Steele 客观方法与极限存在性）；若保持 O(1)，
则为长程关联（RSB 障碍的又一表现）。

方法：共同随机数耦合的两种边界初始化，沿同一随机输入序列演化 h 步，
测量配对差 delta_h = mean_i |q0_A[i] - q0_B[i]|（L1）与均值差。
  A（空边界）  : (q0,qR) = (1,0)
  B（占据边界）: (q0,qR) = (0,0)  （qX=1，占据并向下附着）
有限 beta 用 bp_update；beta=inf 用 ms_update（gamma=q0, rho=qR 对应）。

用法: python research/statphys/gw_boundary_insensitivity.py
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling.paths import out as _out  # noqa: E402
from decycling import cavity as C          # noqa: E402

OUT = _out("cavity", "gw_boundary.json")


def run(c, beta, h_max=60, N=1 << 16, seed=0):
    rng = np.random.default_rng(seed)
    # 度分布抽样与输入槽（共同随机数：同一批 k 与同一批 partner 索引）
    flat_all, k_all, starts_all = [], [], []
    for _ in range(h_max):
        k = rng.poisson(c, N)
        starts = np.concatenate(([0], np.cumsum(k)))
        flat = rng.integers(0, N, size=int(k.sum()))
        flat_all.append(flat)
        k_all.append(k)
        starts_all.append(starts)
    # 边界初始化（有限 beta 用 (q0,qR)；min-sum 用 (gamma,rho) 的两角点）
    q0A = np.ones(N)
    qRA = np.zeros(N)
    if beta is None:
        q0B = np.zeros(N)
        qRB = np.ones(N)
    else:
        q0B = np.zeros(N)
        qRB = np.zeros(N)
    rows = []
    for h in range(h_max):
        flat, k, starts = flat_all[h], k_all[h], starts_all[h]
        if beta is None:      # min-sum（gamma/rho 成本坐标，取单形两角点初始化）
            q0A, qRA, _ = C.ms_update(flat, k, starts, q0A, qRA, N)
            q0B, qRB, _ = C.ms_update(flat, k, starts, q0B, qRB, N)
        else:
            # 阻尼（damp=0.5 新值权重）：消除周期-2 翻转环伪影（第 9 轮机制）
            n0A, nRA = C.bp_update(flat, k, starts, q0A, qRA, N, beta)
            n0B, nRB = C.bp_update(flat, k, starts, q0B, qRB, N, beta)
            q0A = 0.5 * n0A + 0.5 * q0A
            qRA = 0.5 * nRA + 0.5 * qRA
            q0B = 0.5 * n0B + 0.5 * q0B
            qRB = 0.5 * nRB + 0.5 * qRB
        d = float(np.mean(np.abs(q0A - q0B) + np.abs(qRA - qRB)))
        rows.append(d)
    return rows


def main():
    rep = {}
    for c in (1.5, 2.0, 3.0, 4.0, 6.0):
        for beta in (2.0, 8.0, None):
            rows = run(c, beta)
            key = f"c={c},beta={'inf' if beta is None else beta}"
            rep[key] = rows
            # 衰减率：末段对数斜率
            tail = np.array(rows[-20:])
            with np.errstate(divide="ignore"):
                logt = np.log(np.maximum(tail, 1e-300))
            slope = float(np.polyfit(np.arange(20), logt, 1)[0])
            print(f"{key}: delta_1={rows[0]:.4f}  delta_20={rows[19]:.3e}  "
                  f"delta_60={rows[-1]:.3e}  末段斜率={slope:+.4f}/步")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rep, f, indent=1)
    print("written:", OUT)


if __name__ == "__main__":
    main()

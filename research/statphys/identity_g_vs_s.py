# -*- coding: utf-8 -*-
"""R810: 恒等式 1−α₁(d) = θ_RS(d) 的全曲线双机器交叉验证.

命题 R810-A（候选）：CM(d) 上诱导伪森林计数的退火率函数 G(κ) 与 RS 空腔
（Zhou-2013 伪森林模型，RR 系综）的 (e(β), s(β)) 构成精确对偶：
    G(1 − e(β)) = s(β)  对一切 β（G = EGF 一阶矩率，s = RS 熵密度）。
特例：s(β\*) = 0 ⟺ G(1−e(β\*)) = 0 ⟺ 1−θ_RS(d) = α₁(d)（R805 的端点恒等式）。
两台机器完全独立（popdyn BP 种群 vs EGF Lagrange 闭合）⟹ 曲线逐点吻合即
命题的数值面成立，纸面只剩 Legendre/鞍点桥的严格化。

有限 k 偏置：G 在 k = κn 处有 (A ln k + B)/k 偏置，用 k 与 2k 两点外推
（Richardson 型，项目 L3 协议）。

用法: python research/statphys/identity_g_vs_s.py --d 4 [--betas 2,3,4,6] [--K 700]
落盘: decycling_results/cavity/identity_g_vs_s.json
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling import cavity as CV  # noqa: E402
from decycling.paths import out as _out  # noqa: E402
from research.bounds.pseudoforest_firstmoment import (  # noqa: E402
    fm_rate, npf_log_table)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, default=4)
    ap.add_argument("--betas", default="2,3,4,5,6,8")
    ap.add_argument("--K", type=int, default=700)
    ap.add_argument("--N", type=int, default=65536)
    args = ap.parse_args()
    d = args.d
    betas = [float(x) for x in args.betas.split(",")]
    K = args.K

    Nlog = npf_log_table(d, K)
    Nlog2 = npf_log_table(d, min(2 * K, 1400))
    rows = []
    for beta in betas:
        r = CV.popdyn_rs(("rr", d), beta, N=args.N, relax=600, meas=80,
                         seed=11, adapt=True)
        e, s = float(r["e"]), float(r["s"])
        kappa = 1.0 - e
        k1 = max(50, int(round(kappa * K)))
        k2 = max(100, int(round(kappa * min(2 * K, 1400))))
        if k1 >= K or k2 >= Nlog2.shape[0] or k1 >= Nlog.shape[0]:
            print(f"beta={beta}: k out of range, skip", flush=True)
            continue
        G1 = float(fm_rate(kappa, d, Nlog, k1))
        G2 = float(fm_rate(kappa, d, Nlog2, k2))
        # Richardson 外推 s∞ ≈ (2·G(k2)·k2 − G(k1)·k1)/(2k2 − k1) 型
        # 假设 G_n = s∞ − (A ln n + B)/n：两方程解 s∞（忽略 ln 项的曲率）
        n1, n2 = k1 / kappa, k2 / kappa
        # 未知 s∞ 与 A ln+ B：三点不足，用 (ln n)/n 形态的最小二乘
        # 简化：报告 G1, G2 与 s 的原始差
        d1 = G1 - s
        d2 = G2 - s
        rows.append(dict(beta=beta, e=e, s=s, kappa=kappa, k1=k1, k2=k2,
                         G1=G1, G2=G2, G1_minus_s=d1, G2_minus_s=d2))
        print(f"d={d} beta={beta}: e={e:.5f} s={s:.5f} | G(k={k1})={G1:.5f} "
              f"(Δ={d1:+.5f}) G(k={k2})={G2:.5f} (Δ={d2:+.5f})", flush=True)
    out = {"d": d, "K": K, "rows": rows,
           "note": "命题 R810-A 数值面：G(1−e(β)) vs s(β)；Δ→0 即对偶成立"}
    p = _out("cavity", f"identity_g_vs_s_d{d}.json")
    Path(p).write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R203 · 正则图 d=4 的重构特征值（KS 界 (d-1)λ²）数值计算。

定理 E'（φ/n≥θ_RS）条件于"RS 支局部稳定"。对正则图（度全同=点质量，
有限维线性化），局部稳定 = 重构阈值 KS 界 (d-1)λ²_单输入 < 1，其中
λ_单输入 = 消息更新 2×2 Jacobian 的谱半径。

消息更新（Zhou-2013 伪森林，度 d，发往 1 邻居，d-1 输入）：
  w0=e^{-β}, wR=Q^{d-1}, wX=(d-1)Q^{d-2}(1-q0), Z=w0+wR+wX
  q0'=w0/Z, qR'=wR/Z, Q=q0+qR
解析 Jacobian（对单输入 k，其余 d-2 输入固定）：
  J11=-q0/Z·(d-2)Q^{d-3}(1-q0)
  J12=-q0/Z·[Q^{d-2}+(d-2)Q^{d-3}(1-q0)]
  J21=Q^{d-2}/Z - qR/Z·(d-2)Q^{d-3}(1-q0)
  J22=Q^{d-2}/Z - qR/Z·[Q^{d-2}+(d-2)Q^{d-3}(1-q0)]
KS 重构特征值 = (d-1)·ρ(J)²。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out

OUT = out("finiten", "regular_reconstruction.json")


def fixed_point(d, beta):
    """解正则图 d 的 RS 不动点 (q0, qR)。返回 (q0, qR, Q, Z)。"""
    # 用 q0 参数化：qR = Q^{d-1}/Z, q0 = e^{-β}/Z, Q = q0+qR
    # 消元得 q0 = e^{-β} / (e^{-β} + Q^{d-1} + (d-1)Q^{d-2}(1-q0))，Q = q0 + qR
    # 直接不动点迭代
    q0, qR = 0.5, 0.5
    for _ in range(200000):
        Q = q0 + qR
        w0 = np.exp(-beta)
        wR = Q ** (d - 1)
        wX = (d - 1) * Q ** (d - 2) * (1 - q0)
        Z = w0 + wR + wX
        q0n = w0 / Z
        qRn = wR / Z
        if max(abs(q0n - q0), abs(qRn - qR)) < 1e-14:
            q0, qR = q0n, qRn
            break
        q0, qR = q0n, qRn
    Q = q0 + qR
    w0 = np.exp(-beta)
    wR = Q ** (d - 1)
    wX = (d - 1) * Q ** (d - 2) * (1 - q0)
    Z = w0 + wR + wX
    return q0, qR, Q, Z


def reconstruction_eig(d, beta):
    """返回 KS 重构特征值 (d-1)·ρ(J)²。"""
    q0, qR, Q, Z = fixed_point(d, beta)
    A = (d - 2) * Q ** (d - 3) * (1 - q0)
    J11 = -q0 / Z * A
    J12 = -q0 / Z * (Q ** (d - 2) + A)
    J21 = Q ** (d - 2) / Z - qR / Z * A
    J22 = Q ** (d - 2) / Z - qR / Z * (Q ** (d - 2) + A)
    J = np.array([[J11, J12], [J21, J22]])
    rho = max(abs(np.linalg.eigvals(J)))
    return (d - 1) * rho ** 2, rho


def main():
    d = 4
    rows = {}
    print(f"{'β':>6}{'q0':>10}{'qR':>10}{'ρ(J)':>10}{'(d-1)ρ²':>12}")
    for beta in (0.5, 1, 2, 3, 4, 6, 8, 10, 12, 15, 18, 20, 25, 30):
        q0, qR, Q, Z = fixed_point(d, beta)
        ks, rho = reconstruction_eig(d, beta)
        rows[beta] = dict(q0=round(q0, 6), qR=round(qR, 6),
                          rho_J=round(rho, 6), ks=round(ks, 6))
        print(f"{beta:>6}{q0:>10.4f}{qR:>10.4f}{rho:>10.6f}{ks:>12.6f}",
              flush=True)
    rows["meta"] = dict(d=d, note="regular graph reconstruction eig (d-1)rho(J)^2")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()

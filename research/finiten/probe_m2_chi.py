# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-6（R939 的机器轮最小目标）：M2 的标量易感度 chi_v(beta) 与零温锚。

R939 断言（待核）：
  (i)   M2 侧影响矩阵在 delta-塌缩下退化为标量 I_scalar(beta) = (d-1)·chi_v(beta)，
        其中 chi_v = 单输入 Jacobian 的谱半径（相干模，见 D-16）；
  (ii)  零温锚 chi_v(inf) = ((d-3)/(d-1))^2，即 I_scalar(inf) = (d-3)^2/(d-1)
        （= R895-B 的 KS 代数左端；d=5 恰 1、d=6 为 9/5、d=7 为 25/6）；
  (iii) chi_v(beta) 对 beta 非降（GAP-2），且 d=6 的标量穿越 beta_l^scalar(6) 与 beta*(6)=12.38 的关系待测。

方法：用本项目自己的 BP 更新（cavity._bp_terms / bp_update 的口径，D-16 对齐）：
        w0 = e^{-beta}; wR = Π_k (q0_k+qR_k); wX = wR·Σ_l (1-q0_l)/Q_l;
        输出 (q0,qR) = (w0,wR)/(w0+wR+wX)。
      (1) 先求正则塌缩不动点（d-1 个输入全同 → 2 维不动点，阻尼迭代 + 高精度收尾）；
      (2) 对该不动点求"单输入"2×2 Jacobian（中心差分，两档步长互校）；
      (3) I_scalar = (d-1)·max|lambda|；沿 beta 网格扫描并做 beta→∞ 外推（1/beta 拟合）。
用法: python research/finiten/probe_m2_chi.py [d] [betas_csv] [tag]
输出：decycling_results/finiten/probe_m2_chi_d<d>.json
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402


def update(q0_in, qR_in, beta):
    """给定 (d-1) 个输入消息，输出一个 (q0,qR)（与 bp_update 同式）。"""
    Q = np.maximum(q0_in + qR_in, 1e-300)
    w0 = float(np.exp(-beta))
    wR = float(np.prod(Q))
    wX = wR * float(np.sum((1.0 - q0_in) / Q))
    Z = max(w0 + wR + wX, 1e-300)
    return w0 / Z, wR / Z


def fixed_point(d, beta, iters=20000, tol=1e-15):
    q0, qR = 0.2, 0.2
    for _ in range(iters):
        n0, nR = update(np.full(d - 1, q0), np.full(d - 1, qR), beta)
        if max(abs(n0 - q0), abs(nR - qR)) < tol:
            q0, qR = n0, nR
            break
        q0, qR = 0.5 * n0 + 0.5 * q0, 0.5 * nR + 0.5 * qR
    return q0, qR


def jacobian(d, beta, q0, qR, h):
    """对"单条输入边"的 2×2 中心差分 Jacobian（其余 d-2 个输入固定在不动点）。"""
    base0 = np.full(d - 1, q0)
    baseR = np.full(d - 1, qR)
    J = np.zeros((2, 2))
    for idx, (dq0, dqR) in enumerate([(1.0, 0.0), (0.0, 1.0)]):
        for sgn in (+1.0, -1.0):
            a0, aR = base0.copy(), baseR.copy()
            a0[0] += sgn * h * dq0
            aR[0] += sgn * h * dqR
            o0, oR = update(a0, aR, beta)
            J[0, idx] += sgn * o0 / (2.0 * h)
            J[1, idx] += sgn * oR / (2.0 * h)
    return J


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    betas = [float(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2
                                else [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14,
                                      16, 18, 20, 25, 30, 40, 50, 80, 120, 200, 400])]
    tag = sys.argv[3] if len(sys.argv) > 3 else f"d{d}"
    anchor = (d - 3) ** 2 / (d - 1)
    rows = []
    for b in betas:
        q0, qR = fixed_point(d, b)
        J1 = jacobian(d, b, q0, qR, 1e-7)
        J2 = jacobian(d, b, q0, qR, 1e-5)
        ev1 = np.linalg.eigvals(J1)
        ev2 = np.linalg.eigvals(J2)
        mu1 = (d - 1) * float(np.max(np.abs(ev1)))
        mu2 = (d - 1) * float(np.max(np.abs(ev2)))
        rows.append({"d": d, "beta": b, "q0star": q0, "e_empty": q0,
                     "qRstar": qR, "I_scalar_h1e-7": mu1, "I_scalar_h1e-5": mu2,
                     "fd_rel_gap": abs(mu1 - mu2) / max(mu1, 1e-30),
                     "ev": [complex(x) for x in ev1]})
        print(json.dumps({k: (str(v) if k == "ev" else v) for k, v in rows[-1].items()}),
              flush=True)
    # beta→∞ 外推（用 beta ≥ 20 的点对 1/beta 线性拟合）
    hi = [r for r in rows if r["beta"] >= 20]
    extrap = None
    if len(hi) >= 3:
        x = np.array([1.0 / r["beta"] for r in hi])
        y = np.array([r["I_scalar_h1e-7"] for r in hi])
        A = np.vstack([x, np.ones_like(x)]).T
        slope, intercept = np.linalg.lstsq(A, y, rcond=None)[0]
        extrap = {"intercept_I_inf": float(intercept), "slope": float(slope),
                  "anchor_(d-3)^2/(d-1)": anchor,
                  "rel_err_vs_anchor": float((intercept - anchor) / anchor)}
    # 单调性（GAP-2 检验）
    vals = np.array([r["I_scalar_h1e-7"] for r in rows])
    mono = bool(np.all(np.diff(vals) >= -1e-9))
    rep = {"task": "NUM-6", "d": d, "anchor": anchor, "rows": rows,
           "extrapolation_beta_inf": extrap, "monotone_nondecreasing": mono,
           "verdict": {
               "anchor_ok": (None if extrap is None
                             else abs(extrap["rel_err_vs_anchor"]) < 0.05),
               "monotone_ok": mono}}
    p_out = out("finiten", f"probe_m2_chi_{tag}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 50)
    print(json.dumps({"d": d, "anchor": anchor, "mono": mono, "extrap": extrap,
                      "out": p_out}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()

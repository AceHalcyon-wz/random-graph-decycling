# -*- coding: utf-8 -*-
"""第 8 轮 · β_d(K) 全曲线（RR 系综）—— 与论文 Fig PTpoint1(a) 的定量对照。

判据（第 8 轮更正，见 stab_rr_beta_d.py 的 docstring）：
    RS 局域稳定 ⟺ (K−1)·λ_单输入² < 1 ⟺ **λ_相干 < √(K−1)** ，
其中 λ_相干 是"扰动 delta 种群（= 同时扰动全部 K−1 个输入）"的谱半径，
λ_单输入 是论文 eq:stab1 的 J 的谱半径，两者满足 λ_相干 = (K−1)·λ_单输入
（已在本轮数值验证到 1.00000）。

论文的可对照陈述（FVS1RSBv07.tex §"Local stability results"）：
  "β_l 不是 K 的单调函数：先随 K 下降，在 K 超过 16 后缓慢上升。"
  "β_d 在 RR 图上于 K=16 处取最小值 β_d = 3.64。"
  "K<40 时 β_d 与 β_l 不可区分。"

用法: python research/statphys/stab_rr_beta_d_curve.py [Kmin=3] [Kmax=40] [bmax=80]
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling.paths import out as _out            # noqa: E402

Q_FLOOR = 1e-250


def F_multi(q0s, qRs, beta):
    Q = np.maximum(q0s + qRs, Q_FLOOR)
    w0 = math.exp(-beta)
    wR = float(np.prod(Q))
    z = w0 + wR + wR * float(((1.0 - q0s) / Q).sum())
    return w0 / z, wR / z


def F_coh(q0, qR, beta, m):
    return F_multi(np.full(m, q0), np.full(m, qR), beta)


def _rho(M):
    return float(max(abs(np.linalg.eigvals(M))))


def fixed_point(beta, m, iters=4000, damp=0.9, x0=(0.5, 0.2)):
    q0, qR = float(x0[0]), float(x0[1])
    for _ in range(iters):
        n0, nR = F_coh(q0, qR, beta, m)
        n0 = (1 - damp) * n0 + damp * q0
        nR = (1 - damp) * nR + damp * qR
        d = abs(n0 - q0) + abs(nR - qR)
        q0, qR = n0, nR
        if d < 1e-15:
            break
    n0, nR = F_coh(q0, qR, beta, m)
    return (q0, qR), abs(n0 - q0) + abs(nR - qR)


def fp_best(beta, m):
    best = None
    for x0 in ((0.5, 0.2), (0.9, 0.05), (0.2, 0.6)):
        for damp in (0.5, 0.9, 0.99):
            x, res = fixed_point(beta, m, damp=damp, x0=x0)
            if res < 1e-10 and (best is None or res < best[1]):
                best = (x, res)
    return best


def lam_coh(beta, m, h=1e-7):
    fp = fp_best(beta, m)
    if fp is None:
        return None, None
    q0, qR = fp[0]
    b = np.array(F_coh(q0, qR, beta, m))
    j0 = (np.array(F_coh(q0 + h, qR, beta, m)) - b) / h
    j1 = (np.array(F_coh(q0, qR + h, beta, m)) - b) / h
    return _rho(np.array([j0, j1]).T), (q0, qR)


def beta_d(K, blo=0.05, bhi=80.0, iters=40):
    m = K - 1
    thr = math.sqrt(m)
    llo, _ = lam_coh(blo, m)
    lhi, _ = lam_coh(bhi, m)
    if llo is None or lhi is None:
        return None, (llo, lhi, thr)
    if not (llo < thr < lhi):
        return None, (llo, lhi, thr)
    for _ in range(iters):
        mid = 0.5 * (blo + bhi)
        lm, _ = lam_coh(mid, m)
        if lm is None:
            break
        if lm < thr:
            blo = mid
        else:
            bhi = mid
    return 0.5 * (blo + bhi), (llo, lhi, thr)


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    Kmin = int(float(args.get("Kmin", 3)))
    Kmax = int(float(args.get("Kmax", 40)))
    bmax = float(args.get("bmax", 80))
    Ks = [K for K in (3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20, 25, 30, 40)
          if Kmin <= K <= Kmax]

    rows = []
    print("== β_d(K)：判据 λ_相干 = √(K−1) ==")
    print(f"{'K':>4} {'√(K−1)':>8} {'β_d':>10}   备注")
    for K in Ks:
        bd, (llo, lhi, thr) = beta_d(K, bhi=bmax)
        if bd is None:
            note = f"β∈[0.05,{bmax:g}] 内 λ 恒 < √ (λ(0.05)={llo})" \
                if (llo is not None and llo < thr) else "未捕到穿越"
            print(f"{K:4d} {thr:8.4f} {'-':>10}   {note}")
            rows.append(dict(K=K, sqrt=thr, beta_d=None, lam_lo=llo,
                             lam_hi=lhi))
        else:
            print(f"{K:4d} {thr:8.4f} {bd:10.4f}")
            rows.append(dict(K=K, sqrt=thr, beta_d=bd, lam_lo=llo,
                             lam_hi=lhi))
        sys.stdout.flush()

    vals = [(r["K"], r["beta_d"]) for r in rows if r["beta_d"] is not None]
    print("\n== 与论文对照 ==")
    print("   论文：β_d 在 K=16 取最小值 3.64；K<16 下降，K>16 缓慢上升")
    if vals:
        Kmin_, bdmin = min(vals, key=lambda t: t[1])
        print(f"   实测：最小值 K={Kmin_}，β_d={bdmin:.4f}"
              f"（论文 K=16 / 3.64，相对差 "
              f"{abs(bdmin - 3.64) / 3.64 * 100:.2f}%）")
        dec = all(vals[i][1] >= vals[i + 1][1] - 1e-9
                  for i in range(len(vals) - 1) if vals[i][0] <= Kmin_)
        inc = all(vals[i][1] <= vals[i + 1][1] + 1e-9
                  for i in range(len(vals) - 1) if vals[i][0] >= Kmin_)
        print(f"   形状：K≤{Kmin_} 段不增 = {dec}；K≥{Kmin_} 段不减 = {inc}")

    out = _out("cavity", "rr_beta_d_curve.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(dict(rows=rows,
                       paper=dict(K_argmin=16, beta_d_min=3.64)),
                  fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {out}")


if __name__ == "__main__":
    main()

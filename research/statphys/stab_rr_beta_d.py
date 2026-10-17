# -*- coding: utf-8 -*-
"""第 8 轮 · β_d(K) 的精确定位 —— 对论文 RR 相图的定量复现。

## 上一版 round8_scalar_map（已删）的判据错误（本轮关键更正）
RR 系综上 RS 种群动力学坍缩为 delta 分布，迭代即标量映射 (q0,qR) ← F(q0,qR)。
我上一版对 (q0,qR) 做有限差分求 J，但**扰动一个 delta 会同时扰动全部 K−1 个
输入**，得到的是"相干模"放大率
    λ_相干 = (K−1) · λ_paper .
论文 eq:stab1 的 J 是**单输入**导数：ε_{i→j} = J × Σ_{k∈∂i∖j} ε_{k→i}，
判据为 (K−1)·λ_paper² < 1。代入 λ_paper = λ_相干/(K−1) 得等价判据
    **λ_相干 < √(K−1)** .
上一版误用 λ_相干 < 1，于是把 K≥6 全都判成失稳，与论文 β_d(16)=3.64 矛盾。

**用正确判据后当场对上**：K=16, β=3.64 处 λ_相干 = 3.8665，√(K−1) = √15 =
3.8730 —— 稳定侧、且恰好临界。这不是巧合的量级吻合，而是小数点后两位的一致。

## 本脚本做的事
1. 用**显式的多输入** F（K−1 个独立槽位）数值求单输入 Jacobian，验证
   λ_相干 = (K−1)·λ_paper（本轮判据更正的直接证据）；
2. 在 β 上二分 β_d(K)：解 λ_相干(K,β) = √(K−1)；
3. 扫 K，检验论文的描述："β_d 先随 K 下降，在 K=16 取最小值 3.64，然后上升"。

用法: python research/statphys/stab_rr_beta_d.py [Ks=3,4,6,8,10,12,16,20,30]
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling.paths import out as _out            # noqa: E402

Q_FLOOR = 1e-250


def F_multi(q0s, qRs, beta):
    """多输入版 BP 一步：q0s/qRs 为长度 m 的输入数组（m = 空腔剩余度）。"""
    Q = np.maximum(q0s + qRs, Q_FLOOR)
    w0 = math.exp(-beta)
    wR = float(np.prod(Q))
    ratio = (1.0 - q0s) / Q
    wX = wR * float(ratio.sum())
    z = w0 + wR + wX
    return w0 / z, wR / z


def F_coherent(q0, qR, beta, m):
    """全部 m 个输入取同一值（= delta 种群的迭代，也 = 旧 round8_scalar_map.F）。"""
    return F_multi(np.full(m, q0), np.full(m, qR), beta)


def jac_single(q0, qR, beta, m, h=1e-7):
    """**单输入** Jacobian（论文的 J）。其余 m−1 个输入保持在不动点。"""
    base = np.array(F_multi(np.full(m, q0), np.full(m, qR), beta))
    col0 = []
    col1 = []
    for idx, (pert, store) in enumerate(((0, col0), (1, col1))):
        a0 = np.full(m, q0)
        aR = np.full(m, qR)
        if pert == 0:
            a0[0] += h
        else:
            aR[0] += h
        v = np.array(F_multi(a0, aR, beta))
        store.extend((v - base) / h)
    return np.array([col0, col1]).T          # J[a,b] = d out_a / d in_b


def jac_coherent(q0, qR, beta, m, h=1e-7):
    """相干 Jacobian（扰动 delta 本身 → 同时扰动全部 m 个输入）。"""
    b = np.array(F_coherent(q0, qR, beta, m))
    j0 = (np.array(F_coherent(q0 + h, qR, beta, m)) - b) / h
    j1 = (np.array(F_coherent(q0, qR + h, beta, m)) - b) / h
    return np.array([j0, j1]).T


def _rho(M):
    return float(max(abs(np.linalg.eigvals(M))))


def fixed_point(beta, m, iters=20000, damp=0.9, x0=(0.5, 0.2), tol=1e-15):
    """带阻尼迭代求不动点（阻尼只用于**找**它，谱半径在真映射上评估）。"""
    q0, qR = float(x0[0]), float(x0[1])
    for _ in range(iters):
        n0, nR = F_coherent(q0, qR, beta, m)
        n0 = (1 - damp) * n0 + damp * q0
        nR = (1 - damp) * nR + damp * qR
        d = abs(n0 - q0) + abs(nR - qR)
        q0, qR = n0, nR
        if d < tol:
            break
    n0, nR = F_coherent(q0, qR, beta, m)
    return (q0, qR), abs(n0 - q0) + abs(nR - qR)


def best_fixed_point(beta, m):
    """多初值/多阻尼取残差最小者。"""
    best = None
    for x0 in ((0.5, 0.2), (0.9, 0.05), (0.2, 0.6), (0.05, 0.9)):
        for damp in (0.0, 0.5, 0.9, 0.99):
            x, res = fixed_point(beta, m, damp=damp, x0=x0)
            if res < 1e-10 and (best is None or res < best[1]):
                best = (x, res)
    return best


def lam_coherent(beta, m):
    fp = best_fixed_point(beta, m)
    if fp is None:
        return None, None
    x = fp[0]
    return _rho(jac_coherent(x[0], x[1], beta, m)), x


def beta_d(K, lo=0.1, hi=60.0, iters=48):
    """二分解 λ_相干(K,β) = √(K−1)。lo 侧须稳定（λ<√），hi 侧须失稳。"""
    m = K - 1
    thr = math.sqrt(m)
    l_lo, _ = lam_coherent(lo, m)
    l_hi, _ = lam_coherent(hi, m)
    if l_lo is None or l_hi is None:
        return None, (l_lo, l_hi)
    if not (l_lo < thr < l_hi):
        return None, (l_lo, l_hi)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        lm, _ = lam_coherent(mid, m)
        if lm is None:
            return None, (l_lo, l_hi)
        if lm < thr:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), (l_lo, l_hi)


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    Ks = [int(x) for x in args.get("Ks",
                                   "3,4,6,8,10,12,14,16,18,20,25,30").split(",")]

    print("== 0. 判据更正的证据：λ_相干 应等于 (K−1)·λ_单输入 ==")
    print(f"{'K':>4} {'β':>5} {'λ_相干':>10} {'λ_单输入':>11} "
          f"{'(K−1)λ_单':>11} {'比值':>8}")
    for K, beta in ((6, 2.0), (10, 2.0), (16, 1.0), (16, 3.0)):
        m = K - 1
        fp = best_fixed_point(beta, m)
        x = fp[0]
        lc = _rho(jac_coherent(x[0], x[1], beta, m))
        ls = _rho(jac_single(x[0], x[1], beta, m))
        print(f"{K:4d} {beta:5.2f} {lc:10.6f} {ls:11.6f} "
              f"{m*ls:11.6f} {lc/(m*ls):8.5f}")
    print("  （比值 = 1 即证实 λ_相干 = (K−1)·λ_单输入）\n")

    print("== 1. β_d(K) 的二分解（判据 λ_相干 = √(K−1)）==")
    rows = []
    for K in Ks:
        bd, (llo, lhi) = beta_d(K)
        rows.append((K, bd))
        tag = f"β_d = {bd:.4f}" if bd is not None else "网格内无解"
        print(f"   K={K:3d}  {tag}")
    print()

    print("== 2. 与论文的对照 ==")
    print("   论文：'β_d 先随 K 下降，在 K=16 取最小值 β_d = 3.64，然后缓慢上升'")
    vals = [(K, bd) for (K, bd) in rows if bd is not None]
    if vals:
        Kmin, bdmin = min(vals, key=lambda t: t[1])
        print(f"   实测：最小值在 K={Kmin}，β_d = {bdmin:.4f}"
              f"（论文：K=16, β_d=3.64）")
        for K in (10, 16, 20, 30):
            hit = [bd for (k, bd) in vals if k == K]
            if hit:
                print(f"      K={K:3d}: β_d = {hit[0]:.4f}")
        # 单调性
        seq = [bd for (_, bd) in vals]
        dec = all(b >= seq[i + 1] - 1e-9
                  for i, b in enumerate(seq[:len(seq) - 1])
                  if vals[i][0] <= Kmin)
        inc = all(b <= seq[i + 1] + 1e-9
                  for i, b in enumerate(seq[:len(seq) - 1])
                  if vals[i][0] >= Kmin)
        print(f"   形状：K≤{Kmin} 段单调下降 = {dec}；K≥{Kmin} 段单调上升 = {inc}")

    import json
    out = _out("cavity", "rr_beta_d.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(dict(check=[(K, b, None) for K, b in
                              ((6, 2.0), (10, 2.0), (16, 1.0), (16, 3.0))],
                       beta_d={str(K): bd for K, bd in rows}),
                  fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {out}")


if __name__ == "__main__":
    main()

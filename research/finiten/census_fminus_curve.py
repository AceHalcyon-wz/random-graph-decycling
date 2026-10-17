# -*- coding: utf-8 -*-
"""R809: F₋(c) 逐 c 曲线——renewal 特征方程负根与 flip 阈值的标量化判决.

R800-R802 机理：census 前向算子 A = c·P|_{1^⊥} 的失稳 = atom 模经 λ = −1 的
flip 分岔；块分解（0 = 再生原子）给 renewal 特征方程
    μ = b₀ + ⟨p, (μI−Q)⁻¹ β⟩（μ = λ/c，纯线性代数恒等式，R798）。
flip 阈值 ⟺ μ = −1/c 穿越 ⟺ 标量条件
    F₋(c) := 1/c + b₀ − ⟨p, (Q+I/c)⁻¹ β⟩ = 0。
判决内容：
  (a) F₋(c) 的零点是否与 c\* = 5.52±0.03 重合（R791/R793/R801 三口径）；
  (b) 标量方程负根 μ₋(c) 与直接对角化 λ_atom(c)/c 是否逐位一致
      （验证 R801 的 atom 模 = renewal 根，非内部模）；
  (c) 若 (a)(b) 成立，S1 证明目标精确化为「控制 F₋(c) > 0 于 c ≤ 5.4」。

用法: python research/finiten/census_fminus_curve.py [cs] [M] [nsamp] [reps]
落盘: decycling_results/finiten/census_fminus_curve.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def scalar_negative_root(b0, p, beta, Q, c, lo=-2.0, hi=-0.01, iters=200):
    """解 μ = b₀ + p(μI−Q)⁻¹β 的负根（在 (lo,hi) 内二分 F(μ)=μ−b₀−p(μI−Q)⁻¹β）."""
    I = np.eye(Q.shape[0])

    def F(mu):
        w = np.linalg.solve(mu * I - Q, beta)
        return mu - b0 - float(p @ w)

    flo, fhi = F(lo), F(hi)
    if not (flo * fhi < 0):
        return None, (flo, fhi)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        fm = F(mid)
        if flo * fm < 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi), (flo, fhi)


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1
                             else ['4.0', '5.0', '5.25', '5.5', '5.55',
                                   '5.75', '6.0', '8.0'])]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 120000
    reps = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    X = 0.5
    res = {}
    for c in cs:
        a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, 2000, 0.3, 0.2,
                                             np.ones(M), seed=0)
        A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=99,
                                          reps=reps)
        P = (A + L0[:, None]) / c
        # 顶 |·| 本征值与 atom 模识别（g₀ 大）
        wA, vA = np.linalg.eig(A)
        order = np.argsort(-np.abs(wA))
        lam_top = wA[order[:3]]
        # atom 模 = g₀ 分量最大的模（R801 判据）
        g0s = []
        for t in order[:4]:
            g = np.real(vA[:, t])
            g = g / np.linalg.norm(g)
            g0s.append((float(abs(g[0])), t))
        g0s.sort(reverse=True)
        atom_t = g0s[0][1]
        lam_atom = complex(wA[atom_t])
        # 块对象（R797 口径：列 = from）
        b0 = float(P[0, 0])
        p_row = P[0, 1:].copy()
        beta = P[1:, 0].copy()
        Q = P[1:, 1:].copy()
        Ic = np.eye(M - 1) / c
        resolvent_term = float(p_row @ np.linalg.solve(Q + Ic, beta))
        Fminus = 1.0 / c + b0 - resolvent_term
        # 转置口径对照（防 D-55 族方向错误）
        Pt = P.T
        b0t = float(Pt[0, 0])
        pt = Pt[0, 1:]
        bt = Pt[1:, 0]
        Qt = Pt[1:, 1:]
        try:
            fmt = 1.0 / c + b0t - float(pt @ np.linalg.solve(Qt + Ic, bt))
        except np.linalg.LinAlgError:
            fmt = float('nan')
        # 标量负根（行口径）
        mu_neg, br = scalar_negative_root(b0, p_row, beta, Q, c)
        row = {
            'F_minus': round(Fminus, 6),
            'F_minus_transpose': round(float(fmt), 6),
            'b0': round(b0, 6), 'resolvent_term': round(resolvent_term, 6),
            'mu_neg_scalar': (round(float(mu_neg), 6)
                              if mu_neg is not None else None),
            'mu_neg_from_atom': round(float(lam_atom.real / c), 6),
            'lam_atom': round(float(lam_atom.real), 6),
            'lam_atom_imag': round(float(lam_atom.imag), 6),
            'top3_abs_lam': [round(float(abs(x)), 6) for x in lam_top],
            'g0_top4': [round(x[0], 4) for x in g0s],
            'bracket': (round(float(br[0]), 5), round(float(br[1]), 5))
            if mu_neg is None else None,
            'atom_mass': round(float(a), 5),
        }
        res[str(c)] = row
        print(f"c={c}: F₋={Fminus:+.5f} (T口径 {fmt:+.5f}) | "
              f"μ₋(scalar)={row['mu_neg_scalar']} vs λ_atom/c="
              f"{row['mu_neg_from_atom']:+.5f} | λ_atom={row['lam_atom']:+.5f} "
              f"| ρ(A)=|λ_top|={row['top3_abs_lam'][0]:.5f}", flush=True)
    p = Path(str(ROOT), 'decycling_results', 'finiten',
             'census_fminus_curve.json')
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()

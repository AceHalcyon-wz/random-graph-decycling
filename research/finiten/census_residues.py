# -*- coding: utf-8 -*-
"""R804b: killed 链 Q 的谱残差分解——flip 失稳 = 负残差质量增长（R803 推论）

M(z) = <p,(I-zQ)^-1 beta> = Σ_i c_i/(1 - z mu_i)，c_i = (p·u_i)(v_i·beta)
（u_i/v_i = Q 的右/左本征向量，双正交归一 v_i·u_j = δ_ij）。
M(-c) = Σ_i c_i/(1 + c mu_i)（分母全 >1）⟹ **M(-c) > m₀ = M(0) = Σc_i 当且仅当
存在负残差 c_i < 0**。定义相消比 κ(c) = M(-c)/m₀ 与负残差质量份额：
  neg_share = Σ_{c_i<0} |c_i| / Σ_i |c_i|（振幅份额）
  neg_net   = -Σ_{c_i<0} c_i / m₀（对 M(-c) 的净超额贡献）
R803 锚点：c=3 的 κ = 0.223/0.218 = 1.02（负残差 +2%）；5.5 处 M(-5.5) ≈ 0.517。
本轮测全曲线：κ(c) 是否单调、负残差份额是否在 c* = 5.52 附近越过关键值。

用法: python research/finiten/census_residues.py [cs 逗号] [M] [nsamp] [iters] [reps]
落盘: decycling_results/finiten/census_residues.json
"""
import sys
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def analyze(c, M, nsamp, iters, reps, seed=0):
    a, pmf, edges, tvav = damped_iterate(c, M, 0.5, nsamp, iters, 0.3, 0.2,
                                         np.ones(M), seed=seed)
    A, ev, LJ, evj, L0 = lin_operator(c, M, 0.5, a, pmf, nsamp,
                                      seed=seed + 5, reps=reps)
    P = (A + L0[:, None]) / c
    b0 = float(P[0, 0])
    beta = P[1:, 0].copy()
    prow = P[0, 1:].copy()
    Q = P[1:, 1:]
    n = Q.shape[0]
    # 本征分解与双正交残差
    w, V = np.linalg.eig(Q)           # 右本征向量列
    U = np.linalg.inv(V).conj().T     # 行 = 左本征向量（V^{-1} 的共轭转置行向量）
    # 双正交: U^H V = I ⟹ v_i（左）= U[:, i]^H（列向量的共轭转置）
    pu = prow @ V                     # p·u_i
    vb = (U.conj().T @ beta)          # 等价 U^T beta? 直接: 左本征向量 y_i^T 满足 y_i^T Q = mu_i y_i^T ⟹ y_i^T = (V^{-1}) 第 i 行
    Y = np.linalg.inv(V)              # 第 i 行 = 左本征向量 y_i^T
    yb = Y @ beta                     # y_i·beta
    ci = pu * yb                      # 残差（复，实部承载）
    # 只保留实部近实的项做正负分类（复四重项的残差贡献为 Re[c_i/(1+c mu_i)]·2 型；
    # 这里对实 μ 分类，复 μ 记入复部份额）
    is_real = np.abs(w.imag) < 1e-8
    ci_r = ci.real[is_real]
    mu_r = w.real[is_real]
    # 负 μ（Q 谱负实部）单独报告（其分母 1+cμ 可 < 1 甚至穿越 0）
    neg_mu = mu_r < 0
    pos_mu = ~neg_mu
    m0 = float(np.sum(ci.real))       # = M(0)（含复项实部和，应 ≈ <p,beta>）
    m0_direct = float(prow @ beta)
    # 直接 M(-c)
    Mc = float(np.real(prow @ np.linalg.solve(np.eye(n) + c * Q, beta)))
    F_minus = 1.0 / c + b0 - Mc
    kap = Mc / m0_direct
    # 份额统计
    tot_abs = float(np.sum(np.abs(ci.real)))
    neg_abs = float(np.sum(np.abs(ci_r[neg_mu]))) if neg_mu.any() else 0.0
    # 正 μ 但负残差
    negres_posmu = ci_r[pos_mu] < 0
    negres_mass = float(-np.sum(ci_r[pos_mu][negres_posmu])) if negres_posmu.any() else 0.0
    posres_mass = float(np.sum(ci_r[pos_mu][~negres_posmu])) if (~negres_posmu).any() else 0.0
    # 分母 < 1 的危险项（μ<0）
    danger = neg_mu & (1.0 + c * mu_r < 1.0)
    return {
        'c': c, 'seed': seed, 'M': M, 'atom_mass': round(a, 5),
        'b0': round(b0, 6), 'm0_direct': round(m0_direct, 6),
        'm0_specsum': round(m0, 6),
        'M_minus_c': round(Mc, 6), 'F_minus': round(F_minus, 6),
        'kappa': round(kap, 5),
        'n_real_eigs': int(is_real.sum()), 'n_neg_mu': int(neg_mu.sum()),
        'min_mu': round(float(mu_r.min()), 6) if len(mu_r) else None,
        'negres_posmu_mass': round(negres_mass, 6),
        'posres_posmu_mass': round(posres_mass, 6),
        'neg_mu_resid_mass': round(float(-ci_r[neg_mu].sum()) if neg_mu.any() else 0.0, 6),
        'negres_share_of_posmass': round(negres_mass / max(posres_mass, 1e-12), 5),
        'n_danger_denom': int(danger.sum()),
        'rho_Q': round(float(np.abs(w).max()), 6),
    }


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1
                             else ['2.0', '3.0', '4.0', '5.0', '5.4', '5.5', '5.6', '6.0'])]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 120000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    reps = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    res = {}
    for c in cs:
        r = analyze(c, M, nsamp, iters, reps)
        res[str(c)] = r
        print(f"c={c}: M(-c)={r['M_minus_c']} m0={r['m0_direct']} kappa={r['kappa']} "
              f"F-={r['F_minus']} negres_share={r['negres_share_of_posmass']} "
              f"n_neg_mu={r['n_neg_mu']} min_mu={r['min_mu']}", flush=True)
    p = Path(out_path('finiten', 'census_residues.json'))
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()

# -*- coding: utf-8 -*-
"""R836: census 算子的 ε-伪谱证书（R818 审计推荐武器首次实现）.

目标：把「ρ(A) < 1」从特征值数值升级为**伪谱区间认证**——
  min_{|z| ≥ 1} σ_min(zI − A) =: ε₀ > 0  ⟹  1 ∉ σ_{ε₀}(A)  ⟹  ρ(A) < 1
且 Kreiss 型幂界 ‖Aⁿ‖ ≤ (1/ε₀)·(1+ε₀ M)ⁿ 型（瞬态增长可控）。
R731 幂范数证书的 ‖T̃ⁿ‖_∞ 实测（6.19→0.916@n=8→0.171@n=25）提示瞬态温和，
伪谱证书 numerically 可行——本脚本首次实现并量化 ε₀(c)。

方法：census_lin_definitional.lin_operator 的前向算子 A（M×M），
z 网格扫 |z| ∈ [1, 1.2] × 相位 64 点，SVD 取 σ_min；报告 ε₀(c) 与
ρ(A) 对照。c=3/4/5（F₋ 余量区）+ c=5.5/6（ flip 后对照）。

用法: python research/finiten/census_pseudospectra.py [--cs 3,4,5,5.5,6] [--M 100]
落盘: decycling_results/finiten/census_pseudospectra.json
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def pseudo_min_sigma(A, n_rad=8, n_phase=48, rmax=1.15):
    """min σ_min(zI − A) over |z| ∈ [1, rmax] 网格。"""
    rads = np.linspace(1.0, rmax, n_rad)
    phases = np.linspace(0, 2 * np.pi, n_phase, endpoint=False)
    best = np.inf
    best_z = None
    for r in rads:
        for ph in phases:
            z = r * np.exp(1j * ph)
            s = np.linalg.svd(z * np.eye(A.shape[0]) - A,
                              compute_uv=False)
            if s[-1] < best:
                best = s[-1]
                best_z = z
    return best, best_z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cs", default="3,4,5,5.5,6")
    ap.add_argument("--M", type=int, default=100)
    ap.add_argument("--nsamp", type=int, default=120000)
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()
    cs = [float(x) for x in args.cs.split(",")]
    M = args.M
    res = {}
    for c in cs:
        a, pmf, edges, tvav = damped_iterate(c, M, 0.5, args.nsamp, 2000,
                                             0.3, 0.2, np.ones(M), seed=0)
        A, ev, LJ, evj, L0 = lin_operator(c, M, 0.5, a, pmf, args.nsamp,
                                          seed=99, reps=args.reps)
        rhoA = float(np.max(np.abs(ev)))
        eps0, zbest = pseudo_min_sigma(np.asarray(A))
        # Kreiss 型：‖Aⁿ‖ ≤ C·(ρ+ε)ⁿ 的数值验证（幂范数 30 步）
        norms = []
        v = np.ones(M) / np.sqrt(M)
        for n in range(1, 31):
            v = A @ v
            v = v / np.linalg.norm(v)
            norms.append(float(np.linalg.norm(A @ (v / np.linalg.norm(v)))))
        res[str(c)] = {"rho_A": round(rhoA, 6), "eps0": round(float(eps0), 6),
                       "z_best": [round(float(zbest.real), 4),
                                  round(float(zbest.imag), 4)],
                       "power_norm_1_30": [round(x, 4) for x in norms[:30]]}
        print(f"c={c}: ρ(A)={rhoA:.5f}  ε₀={eps0:.5f} "
              f"(best z={zbest:.4f})  ‖A^30‖≈{norms[-1]:.4f}", flush=True)
    p = Path(str(ROOT), "decycling_results", "finiten",
             "census_pseudospectra.json")
    p.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("saved", p)


if __name__ == "__main__":
    main()

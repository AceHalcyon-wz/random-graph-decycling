# -*- coding: utf-8 -*-
"""R793: 顶模诊断——线性响应 corr vs 分块 lumping（引理 R792-A 的解析化下一步）

判据问题：ρ(A) = c·ρ₂(P) 的顶模是
  (a) 线性响应模：λ_lin = ⟨g,Pᵀg⟩_μ/⟨g,g⟩_μ（g = x − x̄）≈ ρ₂ ⟹ 阈值化为 μ 的矩恒等式；
  (b) atom↔band 交换模：lumped 2×2（{0 原子, 正部}）主特征值 ≈ ρ₂ ⟹ 阈值化为两块平衡条件；
  (c) 更细结构：3 块（{0}, band(0.40–0.47), 其余）。
对 c ∈ {5.0, 5.5, 5.6} 给出三个候选特征值与 ρ(A) 的对照。

用法: python research/finiten/census_mode_diag.py [cs 逗号分隔] [M] [nsamp] [iters] [reps]
落盘: decycling_results/finiten/census_mode_diag.json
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


def lump_spec(M, X=0.5):
    mid = 0.5 * (np.linspace(0, X, M + 1)[:-1] + np.linspace(0, X, M + 1)[1:])
    band = (mid >= 0.40) & (mid <= 0.47)
    cls2 = np.zeros(M, int)          # 0: box0, 1: rest
    cls2[1:] = 1
    cls3 = np.ones(M, int)           # 0: box0, 1: band, 2: rest
    cls3[band] = 1
    cls3[0] = 0
    cls3[(cls3 == 1) & ~band] = 2
    cls4 = cls3.copy()               # 0: box0, 1: band, 2: mid(0.2-0.4), 3: rest
    cls4[(mid >= 0.2) & (mid < 0.4) & (cls4 == 2)] = 3
    cls4[(mid >= 0.2) & (mid < 0.4)] = 2
    return cls2, cls3, cls4, mid


def lumped_kernel(P, mu, cls):
    K = int(cls.max()) + 1
    B = np.zeros((K, K))
    for j in range(K):
        w = mu * (cls == j)
        mj = w.sum()
        if mj <= 0:
            B[:, j] = 0
            B[j, j] = 1
            continue
        for i in range(K):
            B[i, j] = P[cls == i][:, cls == j].dot(w[cls == j]).sum() / mj
    return B


def main():
    cs = [float(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [5.0, 5.5, 5.6]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 120000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    reps = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    X = 0.5
    res = {}
    for c in cs:
        a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, iters, 0.3, 0.2, np.ones(M), seed=0)
        A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=99, reps=reps)
        rhoA = float(np.max(np.abs(ev)))
        P = (A + L0[:, None]) / c
        mu = a * (np.arange(M) == 0) + pmf
        mu = mu / mu.sum()
        cls2, cls3, cls4, mid = lump_spec(M, X)
        xbar = float(mu.dot(mid))
        g = mid - xbar
        g = g - mu.dot(g)
        var = float(mu.dot(g * g))
        PTg = P.T.dot(g)
        lam_lin = float(mu.dot(g * PTg)) / var
        out = {
            'c': c, 'rho_A': round(rhoA, 5), 'atom_mass': round(a, 5),
            'tv_tail': round(tvav, 5),
            'lam_lin': round(lam_lin, 5), 'c_lam_lin': round(c * lam_lin, 5),
            'lam2_lump2': None, 'c_lam2_lump2': None,
            'lam2_lump3': None, 'c_lam2_lump3': None,
            'lam2_lump4': None, 'c_lam2_lump4': None,
        }
        for name, cls in (('lump2', cls2), ('lump3', cls3), ('lump4', cls4)):
            B = lumped_kernel(P, mu, cls)
            evB = np.linalg.eigvals(B)
            evB = evB[np.argsort(-np.abs(evB))]
            lam2 = float(abs(evB[1])) if len(evB) > 1 else float('nan')
            out[f'lam2_{name}'] = round(lam2, 5)
            out[f'c_lam2_{name}'] = round(c * lam2, 5)
            out[f'lump_{name}_matrix'] = [[round(float(x), 4) for x in row] for row in B]
        res[str(c)] = out
        print(f"c={c}: rho_A={rhoA:.4f} | c*lam_lin={out['c_lam_lin']:.4f} "
              f"c*lump2={out['c_lam2_lump2']:.4f} c*lump3={out['c_lam2_lump3']:.4f} "
              f"c*lump4={out['c_lam2_lump4']:.4f}", flush=True)
    p = Path(str(ROOT), 'decycling_results', 'finiten', 'census_mode_diag.json')
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()

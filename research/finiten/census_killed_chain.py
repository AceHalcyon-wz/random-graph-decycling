# -*- coding: utf-8 -*-
"""R797: 再生结构判决——killed 链 rho(Q) vs rho2(P)（再生原子理论的可用性测试）

0 是 P 链的真再生原子（x=0 处 P(0,·)=beta 与历史无关）。经典再生分解：
spec(P) ⊆ spec(Q) ∪ {renewal 根}，Q = 内部→内部 killed 核（sub-Markov），
QSD = Q 的主本征向量。本脚本测：
  (a) rho(Q) 与 c·rho(Q) 对照 rho(A)（判 killed 链谱是否承载慢模）；
  (b) QSD（Q 主右特征向量）与 A 顶本征向量的内部部分（w/μ 的形状对照）；
  (c) P(0,·) 重启分布 beta 与 QSD 的耦合度。
判据：c·rho(Q) ≈ rho(A) ⟹ killed 链准平稳理论承载慢模（解析走 QSD 路线）；
c·rho(Q) ≫ rho(A) ⟹ 再生耦合主导，须走 Markov 重根方程。

用法: python research/finiten/census_killed_chain.py [cs] [M] [nsamp] [iters] [reps]
落盘: decycling_results/finiten/census_killed_chain.json
"""
import sys
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1
                             else ['4.0', '5.0', '5.5', '6.0'])]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 120000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    reps = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    X = 0.5
    res = {}
    for c in cs:
        a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, iters, 0.3, 0.2,
                                             np.ones(M), seed=0)
        A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=99, reps=reps)
        rhoA = float(np.max(np.abs(ev)))
        P = (A + L0[:, None]) / c
        # killed 核：内部 = 箱 1..M-1（箱 0 = 原子 + 近零层）
        Q = P[1:, 1:]
        evQ = np.linalg.eigvals(Q)
        evQ = evQ[np.argsort(-np.real(evQ))]
        rhoQ = float(np.max(np.abs(evQ)))
        # QSD = Q 的主右特征向量（Perron，实正）
        wQ, vQ = np.linalg.eig(Q)
        k = int(np.argmax(np.real(wQ)))
        qsd = np.real(vQ[:, k])
        qsd = qsd / qsd.sum()
        # A 顶本征向量（测度空间）→ 函数空间 g = w/μ 的内部部分，与 QSD 对照
        wA, vA = np.linalg.eig(A)
        ka = int(np.argmax(np.abs(wA)))
        g = np.real(vA[:, ka])
        g = g / np.sqrt(np.sum(g * g))
        mu_int = pmf[1:] / max(pmf[1:].sum(), 1e-12)
        mu_full = a * (np.arange(M) == 0) + pmf
        g_int = g[1:] / np.maximum(mu_full[1:], 1e-12)
        # 形状对照：把两者都归一到 L1=1 后算相关/L1 距离（箱公共）
        qn = qsd / max(qsd.sum(), 1e-12)
        gn = np.abs(g_int) / max(np.abs(g_int).sum(), 1e-12)
        l1 = float(0.5 * np.abs(qn - gn).sum())
        corr = float(np.corrcoef(qn, gn)[0, 1])
        # 重启分布 beta = P(0, 内部)（列 = 从原子出发）
        beta = P[1:, 0] / max(P[1:, 0].sum(), 1e-12)
        beta_qsd_l1 = float(0.5 * np.abs(beta / beta.sum() - qn).sum())
        res[str(c)] = {
            'rho_A': round(rhoA, 5), 'rho2_P': round(rhoA / c, 5),
            'rho_Q': round(rhoQ, 5), 'c_rho_Q': round(c * rhoQ, 5),
            'qsd_vs_eigvec_L1': round(l1, 4), 'qsd_vs_eigvec_corr': round(corr, 4),
            'beta_vs_qsd_L1': round(beta_qsd_l1, 4),
            'atom_mass': round(a, 5), 'tv_tail': round(tvav, 5),
            'qsd_profile_q': [round(float(x), 5) for x in qn[::max(1, M // 20)]],
            'g_profile_q': [round(float(x), 5) for x in gn[::max(1, M // 20)]],
            'beta_profile_q': [round(float(x), 5) for x in (beta / beta.sum())[::max(1, M // 20)]],
        }
        print(f"c={c}: rho_A={rhoA:.4f} rho2P={rhoA/c:.4f} | rho_Q={rhoQ:.4f} "
              f"c*rho_Q={c*rhoQ:.4f} | qsd~eig L1={l1:.3f} corr={corr:.3f} "
              f"beta~qsd L1={beta_qsd_l1:.3f}", flush=True)
    p = Path(str(ROOT), 'decycling_results', 'finiten', 'census_killed_chain.json')
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()

# -*- coding: utf-8 -*-
"""R801: 带号 atom 模追踪——阈值的干净估计器（R800 的后续）

R800 发现：失稳 = atom 模（g₀ ≠ 0）的本征值经 λ = −1 的 flip 穿越；内部模族
（g₀ = 0）在 c ≤ 6 全部 < 1。ρ = max|·| 在 c≈5.5 处两族近简并（模次序随 M/seed
洗牌 ⟹ R793 的 ±0.008 系统误差）。本脚本按"最大 |g₀| 识别 atom 模"，追踪其**带号**
本征值 λ_atom(c) 与内部族顶 λ_int(c)，二者的 −1 / +1 穿越分别定阈值与第二不稳性。

用法: python research/finiten/census_flip_track.py [cs] [seeds] [M] [nsamp] [iters] [reps]
落盘: decycling_results/finiten/census_flip_track.json
"""
import sys
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def analyze(c, M, nsamp, iters, reps, seed):
    X = 0.5
    a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, iters, 0.3, 0.2,
                                         np.ones(M), seed=seed)
    A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=seed + 99, reps=reps)
    w, v = np.linalg.eig(A)
    # 归一化本征向量，按 |g0| 排序识别 atom 模（g0 = |v[0]|，向量 L2 归一）
    norms = np.linalg.norm(np.real(v), axis=0)
    g0 = np.abs(np.real(v[0, :])) / norms
    order = np.argsort(-np.abs(w))
    # atom 模 = |g0| 最大的本征对（在 |λ| > 0.5 的模中）
    atom_k = None
    for k in order:
        if abs(w[k]) > 0.5 and g0[k] > 1e-6:
            if atom_k is None or g0[k] > g0[atom_k]:
                atom_k = k
    # 内部族顶 = g0 ≈ 0 的模中 |λ| 最大者
    int_k = None
    for k in order:
        if abs(w[k]) > 0.5 and g0[k] < 1e-3:
            if int_k is None or abs(w[k]) > abs(w[int_k]):
                int_k = k
    lam_atom = float(np.real(w[atom_k])) if atom_k is not None else None
    g0_atom = float(g0[atom_k]) if atom_k is not None else None
    lam_int = float(np.real(w[int_k])) if int_k is not None else None
    return {
        'lam_atom': (round(lam_atom, 5) if lam_atom is not None else None),
        'g0_atom': (round(g0_atom, 4) if g0_atom is not None else None),
        'lam_int': (round(lam_int, 5) if lam_int is not None else None),
        'rho_A': round(float(np.max(np.abs(w))), 5),
        'atom_mass': round(a, 5), 'tv_tail': round(tvav, 5),
    }


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1
                             else ['5.4', '5.45', '5.5', '5.55', '5.6'])]
    seeds = [int(s) for s in (sys.argv[2].split(',') if len(sys.argv) > 2
                              else ['0', '1'])]
    M = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    nsamp = int(sys.argv[4]) if len(sys.argv) > 4 else 120000
    iters = int(sys.argv[5]) if len(sys.argv) > 5 else 2000
    reps = int(sys.argv[6]) if len(sys.argv) > 6 else 3
    res = {}
    for c in cs:
        rows = []
        for s in seeds:
            r = analyze(c, M, nsamp, iters, reps, s)
            r['seed'] = s
            rows.append(r)
            print(f"c={c} s={s}: lam_atom={r['lam_atom']} (g0={r['g0_atom']}) "
                  f"lam_int={r['lam_int']} rho={r['rho_A']}", flush=True)
        la = [r['lam_atom'] for r in rows if r['lam_atom'] is not None]
        li = [r['lam_int'] for r in rows if r['lam_int'] is not None]
        res[str(c)] = {
            'rows': rows,
            'lam_atom_mean': round(float(np.mean(la)), 5) if la else None,
            'lam_atom_sd': round(float(np.std(la)), 5) if la else None,
            'lam_int_mean': round(float(np.mean(li)), 5) if li else None,
            'lam_int_sd': round(float(np.std(li)), 5) if li else None,
        }
    # 大 c 顶模符号检查（第二不稳性）
    for c in (8.0, 10.0):
        r = analyze(c, M, nsamp, iters, reps, 0)
        res[str(c)] = {'top_check': r}
        print(f"c={c}: lam_atom={r['lam_atom']} (g0={r['g0_atom']}) "
              f"lam_int={r['lam_int']} rho={r['rho_A']}", flush=True)
    p = Path(str(ROOT), 'decycling_results', 'finiten', 'census_flip_track.json')
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()

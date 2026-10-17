# -*- coding: utf-8 -*-
"""R791: 钉死零温 RS 局部稳定阈值 c*（前向定义级算子）+ 全轴稳健性

R790 粗定位 c* ∈ (5.0, 5.5)，但 g(c)=ρ(A)−1 在该区极平（−0.005→+0.002）且顶特征值
成簇（簇宽 ~0.02 ⟹ 单点单 seed 不可判）。本脚本：
  1. 主网格 c ∈ {2,3,4,5.0,5.25,5.5,5.75,6.0} × 4 seeds（均值±sd 为误差棒）；
  2. 双对象交叉验证：ρ(A) 与 ρ₂(P)（P = L/c 为列随机非负 Markov 核，谱条件好；
     引理：A = c(P − p̃₀1ᵀ) 且 1ᵀA=0 ⟹ ρ(A) = c·ρ₂(P|_{1^⊥})，二者须逐位相合）；
  3. 稳健性轴：damp ∈ {0.15,0.3,0.5}、iters、nsamp、M ∈ {100,200}、reps；
  4. 顶本征向量跟踪（0 原子 ↔ 边缘带模）；合并模式落盘（断点续跑，不覆盖）。

用法: python research/finiten/census_threshold_pin.py [--quick] [--workers 8]
落盘: decycling_results/finiten/census_threshold_pin.json
"""
import sys
import json
import argparse
import traceback
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402

JSON_NAME = 'census_threshold_pin.json'


def _checked_path(name):
    """规范化并校验落盘路径，限制在 decycling_results 内。"""
    p = Path(out_path('finiten', name)).resolve()
    allowed = Path(out_path('finiten')).resolve()
    if allowed not in p.parents:
        raise ValueError(f'result path outside allowed dir: {p}')
    return p


def _save_merged(key, res):
    p = _checked_path(JSON_NAME)
    data = {}
    if p.exists():
        data = json.loads(p.read_text(encoding='utf-8'))
    data[key] = res
    p.write_text(json.dumps(data, indent=1), encoding='utf-8')
    return str(p)


def grid_job(spec):
    (c, damp, iters, nsamp, M, reps, seed) = spec
    key = f'c{c}_d{damp}_i{iters}_n{nsamp}_M{M}_r{reps}_s{seed}'
    try:
        X = 0.5
        a, pmf, edges, tvav = damped_iterate(
            c, M, X, nsamp, iters, damp, 0.2, np.ones(M), seed=seed)
        A, ev, LJ, evj, L0 = lin_operator(
            c, M, X, a, pmf, nsamp, seed=seed + 500, reps=reps)
        rhoA = float(np.max(np.abs(ev)))
        P = (A + L0[:, None]) / c
        colsum_err = float(np.abs(P.sum(axis=0) - 1.0).max())
        evP = np.linalg.eigvals(P)
        evP = evP[np.argsort(-np.abs(evP))]
        perron = complex(evP[0])
        rest = [z for z in evP if abs(z) < 0.9]
        rho2 = float(max(abs(z) for z in rest)) if rest else float('nan')
        top6P = [round(float(abs(z)), 5) for z in rest[:6]]
        w, v = np.linalg.eig(A)
        k = int(np.argmax(np.abs(w)))
        g = np.real(v[:, k])
        g = g / max(np.abs(g).max(), 1e-12)
        mids = 0.5 * (edges[:-1] + edges[1:])
        band = (mids >= 0.40) & (mids <= 0.47)
        res = {
            'c': c, 'damp': damp, 'iters': iters, 'nsamp': nsamp, 'M': M,
            'reps': reps, 'seed': seed,
            'atom_mass': round(a, 5), 'pos_mass': round(float(pmf.sum()), 5),
            'q999': round(float(edges[np.searchsorted(
                np.cumsum(pmf) / max(pmf.sum(), 1e-12), 0.999)]), 4),
            'tv_tail': round(tvav, 5),
            'rho_A': round(rhoA, 6),
            'g': round(rhoA - 1.0, 6),
            'top6_A': [round(float(abs(z)), 5) for z in np.abs(ev)[:6]],
            'rho2_P': round(rho2, 6),
            'c_times_rho2': round(c * rho2, 6),
            'perron_P': [round(perron.real, 6), round(perron.imag, 6)],
            'top6_P_ex': top6P,
            'colsum_err': float(f'{colsum_err:.2e}'),
            'min_P': round(float(P.min()), 6),
            'rho_abs_A': round(float(np.max(np.abs(
                np.linalg.eigvals(np.abs(A))))), 4),
            'norm2_A': round(float(np.linalg.norm(A, 2)), 3),
            'mode_box_argmax': int(np.argmax(np.abs(g))),
            'mode_g0': round(float(g[0]), 4),
            'mode_band_mean': round(float(g[band].mean()) if band.any() else 0.0, 4),
        }
        return key, res, None
    except Exception:
        return key, None, traceback.format_exc()


def run_grid(quick=False, workers=8, refine=False):
    if quick:
        cs, seeds = [3.0, 5.0], [0]
        damp, iters, nsamp, M, reps = 0.3, 1200, 60000, 100, 2
    elif refine:
        cs, seeds = [5.55, 5.6, 5.65, 5.7], [0, 1, 2, 3]
        damp, iters, nsamp, M, reps = 0.3, 2000, 120000, 100, 3
    else:
        cs = [2.0, 3.0, 4.0, 5.0, 5.25, 5.5, 5.75, 6.0]
        seeds = [0, 1, 2, 3]
        damp, iters, nsamp, M, reps = 0.3, 2000, 120000, 100, 3
    specs = [(c, damp, iters, nsamp, M, reps, s) for c in cs for s in seeds]
    if refine:
        # M-偏置映射（顶模 = atom 交换模的 O(1/M) 离散偏置，R786/R788 机制）
        specs += [(5.5, 0.3, 2000, 120000, 300, 3, 0),
                  (5.6, 0.3, 2000, 120000, 200, 3, 0),
                  (5.6, 0.3, 2000, 120000, 200, 3, 1),
                  (5.25, 0.3, 2000, 120000, 200, 3, 0),
                  (5.75, 0.3, 2000, 120000, 200, 3, 0),
                  (5.6, 0.3, 2000, 200000, 100, 3, 0)]
    elif not quick:
        for c in (5.0, 5.5):
            specs += [(c, 0.15, 2000, 120000, 100, 3, 0),
                      (c, 0.5, 2000, 120000, 100, 3, 0),
                      (c, 0.3, 3500, 120000, 100, 3, 0),
                      (c, 0.3, 2000, 200000, 100, 3, 0),
                      (c, 0.3, 2000, 120000, 200, 3, 0),
                      (c, 0.3, 2000, 120000, 100, 5, 1)]
    p = _checked_path(JSON_NAME)
    done = {}
    if p.exists():
        done = json.loads(p.read_text(encoding='utf-8'))
    todo = [s for s in specs
            if f'c{s[0]}_d{s[1]}_i{s[2]}_n{s[3]}_M{s[4]}_r{s[5]}_s{s[6]}' not in done]
    print(f'{len(todo)}/{len(specs)} jobs to run; saving to {p}', flush=True)
    nw = min(workers, len(todo)) if todo else 0
    with ProcessPoolExecutor(max_workers=nw) as ex:
        futs = {ex.submit(grid_job, s): s for s in todo}
        n = 0
        for fut in as_completed(futs):
            key, res, err = fut.result()
            n += 1
            if err is not None:
                print(f'[{n}/{len(todo)}] {key} FAILED\n{err}', flush=True)
                continue
            _save_merged(key, res)
            print(f'[{n}/{len(todo)}] {key}: rho_A={res["rho_A"]:.4f} '
                  f'g={res["g"]:+.4f} rho2_P={res["rho2_P"]:.4f} '
                  f'c*rho2={res["c_times_rho2"]:.4f} a={res["atom_mass"]:.3f} '
                  f'mode0={res["mode_g0"]:+.2f} colsum={res["colsum_err"]}',
                  flush=True)
    print('saved', p, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--refine', action='store_true')
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    run_grid(quick=a.quick, workers=a.workers, refine=a.refine)


if __name__ == '__main__':
    main()

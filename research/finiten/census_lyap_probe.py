# -*- coding: utf-8 -*-
"""R784：Lyapunov 路线 (b) 的数值探针 —— h(x) = e^{αx}（及 (1−2x)^{-p}）的加权增长比

在值域网格口径的 census 矩阵 T 上计算  sup_i |(T h)_i| / h_i
（= 加权 Lyapunov 函数下算子的增长因子；ρ<1 的一个充分判据是存在 h>0 使该 sup < 1）。
同时报告普通 L² 范数与（对照）P(S≤1) 条件权重。

用法: python research/finiten/census_lyap_probe.py [c] [M] [N] [W]
落盘: decycling_results/finiten/census_lyap_probe.json
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_sum
from research.finiten.census_j_convention import census_j


def build_T(c, M, N, W, nsamp, seed=0, burn=300, grid_max=0.5):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, grid_max, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    H = grid_max / (M - 1)
    centers = np.concatenate([[0.0], np.arange(1, M) * H])
    bin_of = np.zeros(N, dtype=np.int64)
    pos = d > 0
    bin_of[pos] = 1 + np.minimum((d[pos] / H).astype(np.int64), M - 2)
    T = np.zeros(M * M); den = np.zeros(M)
    for _ in range(nsamp):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        b0 = np.zeros(N, dtype=np.int64)
        pn = dnew > 0
        b0[pn] = 1 + np.minimum((dnew[pn] / H).astype(np.int64), M - 2)
        parent = np.repeat(np.arange(N), K)
        for h in range(-W, W + 1):
            b = np.clip(b0 + h, 0, M - 1)
            w_i = np.maximum(0.0, 1.0 - np.abs(dnew - centers[b]) / (W * H + 1e-12))
            sel = w_i > 1e-9
            if not np.any(sel):
                continue
            idx = b[parent] * M + bin_of[flat]
            np.add.at(T, idx[sel[parent]], (J * w_i[parent])[sel[parent]])
            den += np.bincount(b, weights=w_i, minlength=M)
    return (T / np.maximum(np.repeat(den, M), 1.0)).reshape(M, M), centers


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    W = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    T, centers = build_T(c, M, N, W, nsamp=80)
    ev = np.linalg.eigvals(T)
    rho = float(max(abs(z) for z in ev))
    res = dict(c=c, M=M, N=N, W=W, rho=round(rho, 4))
    for a in (0.0, 1.0, 2.0, 4.0, 8.0, 16.0):
        h = np.exp(a * centers)
        r = np.abs(T @ h) / np.maximum(h, 1e-300)
        res['h_exp_%.0f' % a] = round(float(r.max()), 4)
    for p in (0.5, 1.0, 1.5, 2.0, 3.0):
        h = (1.0 - 2.0 * centers / max(centers.max() * 1.0000001, 1e-9) + 1e-3) ** (-p)
        r = np.abs(T @ h) / np.maximum(h, 1e-300)
        res['h_cap_%.1f' % p] = round(float(r.max()), 4)
    res['l2'] = round(float(np.linalg.norm(T, 2)), 4)
    print(json.dumps(res), flush=True)
    pth = out_path('finiten', 'census_lyap_probe.json')
    try:
        old = json.load(open(pth))
    except Exception:
        old = []
    old.append(res)
    with open(pth, 'w') as f:
        json.dump(old, f, indent=1)
    print('saved', pth)


if __name__ == '__main__':
    main()

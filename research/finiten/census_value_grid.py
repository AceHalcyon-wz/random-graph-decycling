# -*- coding: utf-8 -*-
"""R779：census 矩阵口径的**值域网格**版本（修正 R774/R778 的秩箱不稳定性）

与 census_matrix_audit 的差别：输入/输出的分箱一律用**固定值域网格**
    箱 0 = {δ ≤ 0}（0 原子所在，物理上唯一的原子，R734-A）
    箱 j = ((j−1)H, jH]，H = 0.5/(M−1)，j = 1..M−1（天花板 0.5 落在最后一箱）
软窗在**值域**上等宽（带宽 = H），故不会出现 R778 的"箱值间距 → 0 ⟹ 带宽失义"。
另加 `--deatom` 选项：把天花板箱内的原子粒子在本箱内均匀散布（物理上箱宽 H 非零，合法）。

用法: python research/finiten/census_value_grid.py [c] [M] [N] [deatom(0/1)] [W]
落盘: decycling_results/finiten/census_value_grid.json
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def to_bin(d, M, H):
    b = np.zeros(len(d), dtype=np.int64)
    pos = d > 0
    b[pos] = 1 + np.minimum((d[pos] / H).astype(np.int64), M - 2)
    return b


def run(c, M=200, N=1 << 16, W=1, deatom=False, nsamp=100, seed=0, burn=300, grid_max=0.5):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, grid_max, N)              # D-46 不变域
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    H = grid_max / (M - 1)
    if deatom:
        # 天花板箱（最后一箱）内的原子粒子：在本箱内均匀散布（箱宽 H 非零）
        thr = 8
        vals, cnts = np.unique(np.round(d, 8), return_counts=True)
        for a, k in zip(vals, cnts):
            if k > thr and a > 0.4:                 # 只处理天花板附近的原子
                m = np.round(d, 8) == a
                d[m] = np.minimum(a - rng.uniform(0.0, H * 0.9, int(m.sum())), a)
    bin_of = to_bin(d, M, H)
    T = np.zeros(M * M)
    den = np.zeros(M)
    centers = np.concatenate([[0.0], (np.arange(1, M)) * H])
    for _ in range(nsamp):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        b0 = to_bin(dnew, M, H)
        parent = np.repeat(np.arange(N), K)
        for h in range(-W, W + 1):
            b = np.clip(b0 + h, 0, M - 1)
            w_i = np.maximum(0.0, 1.0 - np.abs(dnew - centers[b]) / (W * H + 1e-12)) if W > 0 else np.ones(N)
            sel = w_i > 1e-9
            if not np.any(sel):
                continue
            idx = b[parent] * M + bin_of[flat]
            np.add.at(T, idx[sel[parent]], (J * w_i[parent])[sel[parent]])
            den += np.bincount(b, weights=w_i, minlength=M)
    T = (T / np.maximum(np.repeat(den, M), 1.0)).reshape(M, M)
    ev = np.linalg.eigvals(T)
    ev = sorted(ev, key=lambda z: abs(z), reverse=True)
    rho = float(max(abs(z) for z in ev))
    return dict(c=c, M=M, N=N, W=W, deatom=bool(deatom), rho=round(rho, 4),
                top=[round(float(abs(z)), 4) for z in ev[:5]],
                top_signed=[round(float(np.real(z)), 4) for z in ev[:5]],
                last_row_sum=round(float(np.abs(T[M - 1]).sum()), 4),
                max_row_sum=round(float(np.abs(T).sum(axis=1).max()), 4))


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    dam = bool(int(sys.argv[4])) if len(sys.argv) > 4 else False
    W = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    out = run(c, M=M, N=N, W=W, deatom=dam)
    print(json.dumps(out), flush=True)
    p = out_path('finiten', 'census_value_grid.json')
    try:
        old = json.load(open(p))
    except Exception:
        old = []
    old.append(out)
    with open(p, 'w') as f:
        json.dump(old, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()

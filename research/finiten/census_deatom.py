# -*- coding: utf-8 -*-
"""R778：去原子化（de-atomization）对 census 矩阵口径 ρ 的影响
    —— 检验 R777 的预言："ρ=1 由'最大值处原子'驱动；去除原子后 ρ 应下降"。

做法：在跑完 burn-in 的种群上，检测质量 > max(8, N·2e-3) 的原子值（浮点 max-拷贝伪影，
D-34/R734-A），把这些粒子重新散布到 [a−w, a] 的均匀分布（w = 该区间的局部直方图宽度），
再按 R774 的纪律口径（不变域 init + 软窗 W=1）建矩阵、对角化。

用法: python research/finiten/census_deatom.py [c] [M] [N] [W]
落盘: decycling_results/finiten/census_deatom.json
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH/research/finiten")
from decycling.paths import out as out_path
from delta_popdyn_lyapunov import draw_inputs, delta_step
from census_j_convention import census_j


def build_matrix(c, d, M, N, W, rng, nsamp=80):
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    T = np.zeros(M * M); den = np.zeros(M)
    for _ in range(nsamp):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        b0 = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        parent = np.repeat(np.arange(N), K)
        band = np.maximum(np.abs(edge_vals[np.minimum(b0 + 1, M)] - edge_vals[b0]), 1e-12)
        for h in range(-W, W + 1):
            b = np.clip(b0 + h, 0, M - 1)
            w_i = np.maximum(0.0, 1.0 - np.abs(dnew - edge_vals[b]) / (W * band)) if W > 0 else 1.0
            sel = w_i > 1e-9
            if not np.any(sel):
                continue
            idx = b[parent] * M + box_of[flat]
            np.add.at(T, idx[sel[parent]], (J * w_i[parent])[sel[parent]])
            den += np.bincount(b, weights=w_i, minlength=M)
    return (T / np.maximum(np.repeat(den, M), 1.0)).reshape(M, M)


def rho_of(T):
    ev = np.linalg.eigvals(T)
    ev = sorted(ev, key=lambda z: abs(z), reverse=True)
    return float(max(abs(z) for z in ev)), [round(float(abs(z)), 4) for z in ev[:5]]


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    W = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 0.5, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    # 原子检测
    vals, cnts = np.unique(np.round(d, 6), return_counts=True)
    thr = max(8, int(N * 2e-3))
    # R734-A：物理上唯一的原子在 0；其余（尤其天花板 0.5 附近）是 max-拷贝浮点伪影
    atoms = vals[(cnts > thr) & (vals > 1e-3)]
    frac = sum(int(cnts[vals == a][0]) for a in atoms) / N
    print('c=%g: 原子数=%d, 原子质量占比=%.4f, 原子值=%s' % (c, len(atoms), frac, np.round(atoms, 5).tolist()), flush=True)
    T1 = build_matrix(c, d, M, N, W, rng)
    r1, t1 = rho_of(T1)
    d2 = d.copy()
    for a in atoms:
        m = np.round(d2, 6) == a
        k = int(m.sum())
        w = 0.02
        d2[m] = a - rng.uniform(0.0, w, k)
    T2 = build_matrix(c, d2, M, N, W, rng)
    r2, t2 = rho_of(T2)
    out = dict(c=c, M=M, N=N, W=W, atoms=np.round(atoms, 5).tolist(), atom_frac=round(frac, 4),
               rho_raw=round(r1, 4), top_raw=t1, rho_deatom=round(r2, 4), top_deatom=t2)
    print(json.dumps(out), flush=True)
    p = out_path('finiten', 'census_deatom.json')
    old = []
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

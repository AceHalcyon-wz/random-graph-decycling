# -*- coding: utf-8 -*-
"""R787：边界层一维模型 —— "上边缘带 + 0 原子"合成测度上的 census 边缘特征值 λ(w)

动机（R786）：中性/边际模式恒位于支撑的实质上确界 θ_max；数值口径下每个网格箱是"准原子"
故 λ = 1 − O(1/M)。本脚本用**合成测度**把"上边缘的连续化程度"变成显式参数：
    μ = p0·δ_0 + (1−p0)·U[θ_max − w, θ_max]
扫描 w（band 宽度）→ 观察 λ(w) 如何趋于 1（w → 0 的原子极限 = R776/R777 的精确中性模式），
从而给出"物理 δ = 1 − λ 由何决定"的第一手标度关系（幂律指数 s：λ ≈ 1 − C·w^s）。

用法: python research/finiten/census_edge_model.py [c] [M] [N] [w列表]
落盘: decycling_results/finiten/census_edge_model.json
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path


def build_T_synth(c, M, N, w, p0, nsamp, seed=0, theta=0.5, W=2):
    """合成测度的值域网格 census 矩阵（J 用项目 C1 约定）"""
    from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
    from research.finiten.census_j_convention import census_j
    rng = np.random.default_rng(seed)
    N0 = int(N * p0)
    d = np.concatenate([np.zeros(N0), rng.uniform(theta - w, theta, N - N0)])
    H = theta / (M - 1)
    centers = np.concatenate([[0.0], np.arange(1, M) * H])

    def b_of(v):
        b = np.zeros(len(v), dtype=np.int64)
        pn = v > 0
        b[pn] = 1 + np.minimum((v[pn] / H).astype(np.int64), M - 2)
        return b

    bin_of = b_of(d)
    T = np.zeros(M * M); den = np.zeros(M)
    for _ in range(nsamp):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        b0 = b_of(np.clip(dnew, 0, None))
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
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 15)
    ws = [float(x) for x in (sys.argv[4].split(',') if len(sys.argv) > 4 else
                             ['0.5', '0.25', '0.1', '0.05', '0.02', '0.01', '0.005', '0.002'])]
    rows = []
    for w in ws:
        T, centers = build_T_synth(c, M, N, w, p0=0.35, nsamp=60)
        ev = np.linalg.eigvals(T)
        rho = float(max(abs(z) for z in ev))
        rows.append(dict(c=c, M=M, N=N, w=w, rho=round(rho, 5), gap=round(1 - rho, 5)))
        print('c=%g w=%.4f  rho=%.5f  (1-rho=%.5f)' % (c, w, rho, 1 - rho), flush=True)
    p = out_path('finiten', 'census_edge_model.json')
    try:
        old = json.load(open(p))
    except Exception:
        old = []
    old.extend(rows)
    with open(p, 'w') as f:
        json.dump(old, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()

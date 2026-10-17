# -*- coding: utf-8 -*-
import sys, numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build_TA(c, M, N, iters):
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c); d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    TA = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        pos = J > 0
        np.add.at(TA, (bout_rep[pos], boxchild[pos]), J[pos])
        np.add.at(cnt, bout, 1.0)
    TA = TA / np.maximum(cnt[:, None], 1.0)
    return TA, edge_vals


c = 3.0; N = 1 << 16
for M in (200, 400, 800, 1600):
    TA, edge_vals = build_TA(c, M, N, 80)
    rho = max(abs(z) for z in np.linalg.eigvals(TA))
    # 对角占比 & 对角平均
    diag = np.diag(TA)
    offdiag = TA - np.diag(diag)
    mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
    cap = mid > 0.49
    print(f"M={M}: rho(TA)={rho:.5f} 对角和均值={diag.mean():.4f} 非对角和均值={np.abs(offdiag).sum(axis=1).mean():.4f} "
          f"帽区自环均值={diag[cap].mean():.4f} 帽区行和均值={TA[cap].sum(axis=1).mean():.4f}")

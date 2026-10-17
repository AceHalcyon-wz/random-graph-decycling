# -*- coding: utf-8 -*-
import sys, numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build(c, M, N, iters):
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c); d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    TA = np.zeros((M, M)); TBneg = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        pos = J > 0; neg = J < 0
        np.add.at(TA, (bout_rep[pos], boxchild[pos]), J[pos])
        np.add.at(TBneg, (bout_rep[neg], boxchild[neg]), J[neg])
        np.add.at(cnt, bout, 1.0)
    TA = TA / np.maximum(cnt[:, None], 1.0)
    TBabs = -TBneg / np.maximum(cnt[:, None], 1.0)
    return TA, TBabs, edge_vals


c = 3.0; M = 600; N = 1 << 16
TA, TBabs, edge_vals = build(c, M, N, 120)
mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
rowA = TA.sum(axis=1); rowB = TBabs.sum(axis=1)
print("TA 行和(=P(S<=1|box)): min=%.4f max=%.4f" % (rowA.min(), rowA.max()))
print("TBabs 行和: min=%.4f max=%.4f" % (rowB.min(), rowB.max()))
cap = mid > 0.49
print("帽区(δ>0.49) box数=%d TA行和 min/max/mean=%.4f/%.4f/%.4f" %
      (cap.sum(), rowA[cap].min() if cap.sum() else -1,
       rowA[cap].max() if cap.sum() else -1, rowA[cap].mean() if cap.sum() else -1))
ncap = mid <= 0.49
print("非帽区 box数=%d TA行和 min/max/mean=%.4f/%.4f/%.4f" %
      (ncap.sum(), rowA[ncap].min(), rowA[ncap].max(), rowA[ncap].mean()))
print("δ 分布: max=%.6f frac(δ>0.4999)=%.5f" % (mid.max(), (mid > 0.4999).sum() / M))
print("帽区 δ 范围: [%.6f, %.6f]" % (mid[cap].min(), mid[cap].max()))

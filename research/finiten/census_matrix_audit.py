# -*- coding: utf-8 -*-
"""R774：census 矩阵口径的初始化审计（越域 vs 不变域）+ 软输出窗（向量化版）

背景：`census_spectrum.py`（R574 记录 ρ(3)=0.9126）用 init=U(−1,1)——**越域**，违反 D-46/R732。
本脚本（a）对照两种初始化；（b）输出箱的硬指派换成**软窗**（半宽 W 箱的三角核，按值距离），
消除"浮点天花板原子塞进单箱制造超大行和"的输出侧伪影（R734）。输入侧仍用秩箱（次要项）。

用法: python research/finiten/census_matrix_audit.py [c] [M] [N] [W]
落盘: decycling_results/finiten/census_matrix_audit.json
"""
import sys, json
import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def run(c, M=300, N=1 << 16, W=1, init='invariant', nsamp=80, seed=0, burn=300):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 0.5, N) if init == 'invariant' else rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    T = np.zeros(M * M)
    den = np.zeros(M)
    for _ in range(nsamp):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        b0 = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        parent = np.repeat(np.arange(N), K)
        b_par = b0[parent]
        w_par = np.ones(len(flat))
        if W > 0:
            # 三角核按值距离：权重 w_i(h) = max(0, 1 − |dnew_i − edge(h)|/band)
            lo = np.minimum(b0, M - 1)
            band = np.maximum(np.abs(edge_vals[np.minimum(b0 + 1, M)] - edge_vals[lo]), 1e-12)
            shifts = []
            for h in range(-W, W + 1):
                b = np.clip(b0 + h, 0, M - 1)
                w_i = np.maximum(0.0, 1.0 - np.abs(dnew - edge_vals[b]) / (W * band))
                shifts.append((b, w_i))
            # 逐 shift 累加（每次向量化）
            for b, w_i in shifts:
                sel = w_i > 1e-9
                if not sel.any():
                    continue
                idx = b[parent] * M + box_of[flat]
                np.add.at(T, idx[sel[parent]], (J * w_i[parent])[sel[parent]])
                den += np.bincount(b, weights=w_i, minlength=M)
        else:
            idx = b_par * M + box_of[flat]
            np.add.at(T, idx, J)
            den += np.bincount(b0, minlength=M)
    T = (T / np.maximum(np.repeat(den, M), 1.0)).reshape(M, M)
    ev = np.linalg.eigvals(T)
    ev = sorted(ev, key=lambda z: abs(z), reverse=True)
    rho = float(max(abs(z) for z in ev))
    return dict(c=c, M=M, N=N, W=W, init=init, nsamp=nsamp, rho=round(rho, 4),
                top=[round(float(abs(z)), 4) for z in ev[:6]],
                top_signed=[round(float(np.real(z)), 4) for z in ev[:6]],
                perron=[round(float(np.abs(ev[0].real)), 4)])


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    W = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    out = []
    for init in ('invariant', 'u01'):
        for WW in (0, W):
            r = run(c, M=M, N=N, W=WW, init=init)
            out.append(r)
            print(json.dumps(r), flush=True)
    p = out_path('finiten', 'census_matrix_audit.json')
    with open(p, 'w') as f:
        json.dump(out, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()

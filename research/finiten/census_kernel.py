# -*- coding: utf-8 -*-
"""R773：census 谱的第三口径 —— 核平滑（Nadaraya–Watson）无箱投影

动机（R732-R736 的口径审计）：粒子口径的 ρ 被 (i) 秩箱/值箱的箱映射歧义、(ii) 浮点天花板伪原子
污染；密度口径（R736）是根治方向但实现重。本脚本给出一条**廉价中间路线**：
把"分位箱投影"换成"核平滑投影"——迭代量 g 以网格值存储，但子代的 g 值由**核加权平均**给出
（消除箱边界与箱内常数的伪影），其余（形状递归 δ'=min(D,1−N)、J 权重）与权威口径一致。

    h'_i = Σ_k J_k g(δ_k),  J_k = 1[k=argmax] − 1[S>1]      （C1 双侧导数口径）
    g_new(x) = Σ_i h'_i·K((x−δ'_i)/b) / Σ_i K((x−δ'_i)/b)
    ρ 估计   = ‖g_new‖_2 / ‖g_old‖_2   （网格上）

输出：decycling_results/finiten/census_kernel.json
"""
import os
import sys
import json
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'research', 'finiten'))
from delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum  # noqa


def stationary(c, N, seed=0, burn=400, init='invariant'):
    # D-46 / R732 纪律：初始化必须在不变域 δ <= 1/2 内（越域 init 会永久注入超天花板物种）
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 0.5, N) if init == 'invariant' else rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    return d


def kernel_rho(c, N=1 << 16, M=256, band=0.01, iters=60, seed=0, grid_max=0.5):
    d = stationary(c, N, seed=seed, burn=400)
    rng = np.random.default_rng(seed + 777)
    xs = np.linspace(0.0, grid_max, M)
    g = np.sin(7.0 * xs) + 0.5 * np.cos(3.0 * xs)      # 任意非零初值
    rho_hist = []
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        dp = np.maximum(d[flat], 0.0)
        S = seg_sum(dp, K, starts, N)
        # argmax 槽位（首个最大值），tie 用首 argmax（与权威 C1 一致）
        argmax_slot = np.full(N, -1, dtype=np.int64)
        nz = np.flatnonzero(K)
        if nz.size:
            st, en = starts[nz], starts[nz] + K[nz]
            for a, (s0, e0) in enumerate(zip(st, en)):
                seg = dp[s0:e0]
                argmax_slot[nz[a]] = s0 + int(np.argmax(seg))
        is_argmax = np.zeros(len(flat), dtype=np.float64)
        ok = argmax_slot >= 0
        is_argmax[argmax_slot[ok]] = 1.0
        shift = (S > 1.0).astype(np.float64)
        gk = np.interp(d[flat], xs, g)                  # 子代真值处读 g（忠实口径 D-37）
        gathered = gk * (is_argmax - np.repeat(shift, K))
        h = seg_sum(gathered, K, starts, N)
        h = np.where(K == 0, 0.0, h)
        dnew = delta_step(d, flat, starts, K, N)
        # 核平滑求 g_new
        idx = np.clip(np.searchsorted(xs, dnew), 1, M - 1)
        gnew = np.zeros(M)
        wsum = np.zeros(M)
        for a, b in ((idx - 1, idx),):
            pass
        # NW：对每个粒子把 h 摊到 ±1 网格点上（band 只用线性核，快速）
        for kk in (-1, 0, 1):
            j = np.clip(idx + kk, 0, M - 1)
            w = np.maximum(0.0, 1.0 - np.abs(xs[j] - dnew) / band)
            np.add.at(gnew, j, h * w)
            np.add.at(wsum, j, w)
        good = wsum > 1e-12
        gnew[good] /= wsum[good]
        gnew[~good] = 0.0
        nrm = np.linalg.norm(gnew)
        if nrm < 1e-300:
            break
        rho = nrm / np.linalg.norm(g)
        rho_hist.append(float(rho))
        g = gnew
        d = dnew
    return rho_hist


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['3'])]
    N = int(float(sys.argv[2])) if len(sys.argv) > 2 else (1 << 16)
    seeds = [int(x) for x in (sys.argv[3].split(',') if len(sys.argv) > 3 else ['0'])]
    out = {}
    for c in cs:
        for s in seeds:
            rh = kernel_rho(c, N=N, seed=s)
            tail = rh[-15:]
            med = float(np.median(tail)) if tail else None
            out['c=%g_seed=%d' % (c, s)] = dict(c=c, seed=s, N=N, iters=len(rh),
                                                rho_tail=tail, rho_median=med)
            print('c=%g seed=%d N=%d  rho(tail median)=%s  tail=%s' % (
                c, s, N, med, [round(x, 4) for x in tail]), flush=True)
    p = os.path.join(ROOT, 'decycling_results', 'finiten', 'census_kernel.json')
    with open(p, 'w') as f:
        json.dump(out, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()

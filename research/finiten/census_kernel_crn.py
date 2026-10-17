# -*- coding: utf-8 -*-
"""R773：核平滑 census 谱（冻结输入结构 = 固定算子版本，修 D-54）

与 R772 在线版的唯一区别：输入结构 (flat, starts, K) **只抽一次并冻结**，
δ 在固定结构上迭代 ⟹ 线性化是**固定算子**（quenched），单步范数比值即为主特征值的
可靠估计（无每步重抽的方差污染）。

用法：python research/finiten/census_kernel_crn.py [c列表] [N] [seeds]
落盘：decycling_results/finiten/census_kernel_crn.json
"""
import os
import sys
import json
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'research', 'finiten'))
from delta_popdyn_lyapunov import draw_inputs, delta_step, seg_sum  # noqa


def run(c, N=1 << 15, M=256, band=0.01, burn=300, track=120, seed=0, grid_max=0.5):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 0.5, N)                     # D-46 不变域初始化
    flat, starts, K = draw_inputs(rng, N, c)          # 冻结结构（唯一一次）
    for _ in range(burn):
        d = delta_step(d, flat, starts, K, N)
    xs = np.linspace(0.0, grid_max, M)
    g = np.sin(7.0 * xs) + 0.5 * np.cos(3.0 * xs)
    rho_hist = []
    for t in range(track):
        dp = np.maximum(d[flat], 0.0)
        S = seg_sum(dp, K, starts, N)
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
        gk = np.interp(d[flat], xs, g)
        h = seg_sum(gk * (is_argmax - np.repeat(shift, K)), K, starts, N)
        h = np.where(K == 0, 0.0, h)
        dnew = delta_step(d, flat, starts, K, N)
        gnew = np.zeros(M); wsum = np.zeros(M)
        j0 = np.clip(np.searchsorted(xs, dnew), 1, M - 1)
        for kk in (-1, 0, 1):
            j = np.clip(j0 + kk, 0, M - 1)
            w = np.maximum(0.0, 1.0 - np.abs(xs[j] - dnew) / band)
            np.add.at(gnew, j, h * w)
            np.add.at(wsum, j, w)
        good = wsum > 1e-12
        gnew[good] /= wsum[good]
        ng = np.linalg.norm(gnew)
        if ng < 1e-300:
            break
        rho_hist.append(float(ng / np.linalg.norm(g)))
        g = gnew / ng
        d = dnew
    return rho_hist


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['3'])]
    N = int(float(sys.argv[2])) if len(sys.argv) > 2 else (1 << 15)
    seeds = [int(x) for x in (sys.argv[3].split(',') if len(sys.argv) > 3 else ['0'])]
    out = {}
    for c in cs:
        for s in seeds:
            rh = run(c, N=N, seed=s)
            tail = rh[-25:]
            out['c=%g_s=%d' % (c, s)] = dict(c=c, seed=s, N=N, rho_tail=tail,
                                             median=float(np.median(tail)),
                                             iqr=float(np.percentile(tail, 75) - np.percentile(tail, 25)))
            print('c=%g seed=%d N=%d median=%.4f iqr=%.4f' % (c, s, N, out['c=%g_s=%d' % (c, s)]['median'],
                                                              out['c=%g_s=%d' % (c, s)]['iqr']), flush=True)
    p = os.path.join(ROOT, 'decycling_results', 'finiten', 'census_kernel_crn.json')
    with open(p, 'w') as f:
        json.dump(out, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()

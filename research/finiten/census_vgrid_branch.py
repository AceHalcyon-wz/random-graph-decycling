# -*- coding: utf-8 -*-
"""R780：值域网格口径下的 census 算子**分支分解**与中性模式权重

问题（R776/R777 引出）：ρ ≈ 1 的中性模式来自哪一支？
线性化写为 (T~g) = E[1[S≤1]·g(D) − 1[S>1]·Σ_others g(δ)]（D = max 输入的正部，S = Σ 正部）。
本脚本在**值域网格**口径（R779：唯一与 R777 机制自洽的口径）上分别构造
    T_A = 仅 S ≤ 1 构型（"恒等支"：输出 = D，权重 +1 于 argmax）
    T_B = 仅 S > 1 构型（"翻转支"：权重 −1 于全部槽）
并报告 ρ(T_A)、ρ(T_B)、ρ(T_A − T_B) 与 P(S≤1)、P(S>1)、以及顶箱行和——
用于判定"ρ≈1 是否就是 P(S≤1)·(恒等支谱 ≥ 1)"。

用法: python research/finiten/census_vgrid_branch.py [c] [M] [N] [W]
落盘: decycling_results/finiten/census_vgrid_branch.json
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_sum, seg_max
from research.finiten.census_j_convention import census_j


def run(c, M=200, N=1 << 16, W=3, nsamp=60, seed=0, burn=300, grid_max=0.5):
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

    TA = np.zeros(M * M); TB = np.zeros(M * M)
    denA = np.zeros(M); denB = np.zeros(M)
    pS_le = 0.0; pS_gt = 0.0; ntot = 0
    for _ in range(nsamp):
        flat, starts, K = draw_inputs(rng, N, c)
        dp = np.maximum(d[flat], 0.0)
        S = seg_sum(dp, K, starts, N)
        dnew = delta_step(d, flat, starts, K, N)
        # 二分箱
        b0 = np.zeros(N, dtype=np.int64)
        pnew = dnew > 0
        b0[pnew] = 1 + np.minimum((dnew[pnew] / H).astype(np.int64), M - 2)
        # 恒等支权重：+1 于 argmax 槽（S ≤ 1 时 J = 1[k=argmax]）；翻转支：−1 于全部槽（S>1 时 J = 1[k=argmax] − 1）
        argmax_slot = np.full(N, -1, dtype=np.int64)
        nz = np.flatnonzero(K)
        if nz.size:
            st, en = starts[nz], starts[nz] + K[nz]
            for a, (s0, e0) in enumerate(zip(st, en)):
                seg = dp[s0:e0]
                argmax_slot[nz[a]] = s0 + int(np.argmax(seg))
        parent = np.repeat(np.arange(N), K)
        wA = np.zeros(len(flat)); wB = np.zeros(len(flat))
        ok = argmax_slot >= 0
        sl = argmax_slot[ok]
        big = S > 1.0
        wA[sl[~big[ok]]] = 1.0                                  # 恒等支：仅 S ≤ 1 的 argmax
        wB[:] = -big[parent].astype(float)                      # 翻转支：S > 1 的全部槽 −1
        wB[sl] += big[ok].astype(float)                         # 再加 argmax 的 +1
        for W_, T_ in ((wA, TA), (wB, TB)):
            for h in range(-W, W + 1):
                b = np.clip(b0 + h, 0, M - 1)
                w_i = np.maximum(0.0, 1.0 - np.abs(dnew - centers[b]) / (W * H + 1e-12))
                sel = w_i > 1e-9
                if not np.any(sel):
                    continue
                idx = b[parent] * M + bin_of[flat]
                np.add.at(T_, idx[sel[parent]], (W_[parent] * w_i[parent])[sel[parent]])
        for h in range(-W, W + 1):
            b = np.clip(b0 + h, 0, M - 1)
            w_i = np.maximum(0.0, 1.0 - np.abs(dnew - centers[b]) / (W * H + 1e-12))
            denA += np.bincount(b, weights=w_i, minlength=M)   # 共用总分母
        pS_le += float((~big).mean() * nsamp)
        pS_gt += float(big.mean() * nsamp)
        ntot += nsamp
    Dn = np.maximum(np.repeat(denA, M), 1.0)          # 总分母（RAW 口径）
    TA_r = (TA / Dn).reshape(M, M); TB_r = (TB / Dn).reshape(M, M)
    TA, TB = TA_r, TB_r                               # 统一改为 RAW（共分母）口径

    def rho(T):
        ev = np.linalg.eigvals(T)
        return float(max(abs(z) for z in ev)), [round(float(abs(z)), 4) for z in
                                                sorted(ev, key=lambda z: abs(z), reverse=True)[:4]]
    rA, tA = rho(TA); rB, tB = rho(TB); rT, tT = rho(TA + TB)
    curve = {}
    for lam in (0.0, 0.25, 0.5, 0.75, 1.0):
        curve[str(lam)] = round(rho(TA + lam * TB)[0], 4)
    out = dict(c=c, M=M, N=N, W=W, pS_le=round(pS_le / ntot, 4), pS_gt=round(pS_gt / ntot, 4),
               rho_A=rA, top_A=tA, rho_B=rB, top_B=tB, rho_T=rT, top_T=tT,
               top_row_sum=round(float(np.abs(TA + TB)[M - 1].sum()), 4), rho_curve=curve)
    print(json.dumps(out), flush=True)
    p = out_path('finiten', 'census_vgrid_branch.json')
    try:
        old = json.load(open(p))
    except Exception:
        old = []
    old.append(out)
    with open(p, 'w') as f:
        json.dump(old, f, indent=1)
    print('saved', p)
    return out


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['3'])]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    W = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    for c in cs:
        run(c, M=M, N=N, W=W)


if __name__ == '__main__':
    main()

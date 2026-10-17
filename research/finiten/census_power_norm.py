# -*- coding: utf-8 -*-
"""R731+ census 算子的「有限幂范数」证书探针（新判据，非既有路线重复）。

动机：R576/R606 已排除「entrywise 正化」与「T~^k 正性」两条范数路线；R574 给出
rho(T~)=0.9126 < 1 < rho(|T~|)=1.3564（符号相消增益 0.4438）。但**从没有人测过
迹范数/行和的幂次曲线** ‖T~^n‖_inf —— 它可以在「entrywise 仍变号」的前提下因
**退相干/相消累积**而降穿 1。若存在显式 n0 使 ‖T~^n0‖_inf < 1，则 ρ(T~)<1 获得
一条**计算机辅助证书路线**（配合 R275 的离散化误差定理），且该路线**不属于**已
排除的 17 条（正化/奇异值/数值半径/L²/变号/T~²/Krein/P−Q）。

本脚本测:
  (a) ‖T~‖_inf（|T| 行和上确界）与 ‖T~^n‖_inf, n=1..NMAX 的下降曲线；
  (b) 分解 T~ = T_A（选择支，J=+1 于 argmax）− T_B（耗尽支，J=−1 于非 argmax）
      的各自谱/范数，量化「相消发生在哪一支」；
  (c) 每行 |T| 行和 = E[Σ|J| | δ'∈box] 的形状（定位相消最强的 δ 区）。
用法: python research/finiten/census_power_norm.py [c] [M] [N] [iters] [nmax]
"""
import sys, json
import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_sum
from research.finiten.census_j_convention import census_j


def build_T(c, M, N, iters, seed=0):
    """返回 (T, T_A, T_B, T_abs, cnt, edge_vals, order, box_of)。"""
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind="stable")
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])

    T = np.zeros((M, M))
    TA = np.zeros((M, M))
    TB = np.zeros((M, M))
    Tabs = np.zeros((M, M))
    cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        dp = np.maximum(d[flat], 0.0)
        S = seg_sum(dp, K, starts, N)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        exh = S > 1.0
        for i in range(N):
            bi = bout[i]
            s, e = starts[i], starts[i] + K[i]
            if e > s:
                vals = d[flat[s:e]]
                am = int(np.argmax(vals))
                for kk in range(s, e):
                    j = box_of[flat[kk]]
                    T[bi, j] += J[kk]
                    Tabs[bi, j] += abs(J[kk])
                    if exh[i]:
                        TB[bi, j] += 1.0            # 耗尽支贡献 −1
                        if kk == s + am:
                            TB[bi, j] -= 1.0        # argmax 在耗尽支 J=0
                    else:
                        if kk == s + am:
                            TA[bi, j] += 1.0        # 选择支 argmax J=+1
            cnt[bi] += 1.0
    den = np.maximum(cnt[:, None], 1.0)
    return (T / den, TA / den, TB / den, Tabs / den, cnt, edge_vals)


def inf_norm(X):
    return float(np.max(np.sum(np.abs(X), axis=1)))


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 15)
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 80
    nMax = int(sys.argv[5]) if len(sys.argv) > 5 else 25

    T, TA, TB, Tabs, cnt, edge_vals = build_T(c, M, N, iters)
    rowsum_forJ = np.sum(np.abs(T), axis=1)
    rowsum_abs = np.sum(Tabs, axis=1)

    evT = np.linalg.eigvals(T)
    evA = np.linalg.eigvals(TA)
    evB = np.linalg.eigvals(TB)
    evAbs = np.linalg.eigvals(Tabs)

    out = {
        "c": c, "M": M, "N": N, "iters": iters,
        "rho_T": float(max(abs(z) for z in evT)),
        "rho_TA": float(max(abs(z) for z in evA)),
        "rho_TB": float(max(abs(z) for z in evB)),
        "rho_abs": float(max(abs(z) for z in evAbs)),
        "infnorm_T": inf_norm(T),
        "infnorm_TA": inf_norm(TA),
        "infnorm_TB": inf_norm(TB),
        "infnorm_abs": inf_norm(Tabs),
        "rowsum_forJ_min": float(rowsum_forJ.min()),
        "rowsum_forJ_max": float(rowsum_forJ.max()),
        "rowsum_forJ_mean": float(rowsum_forJ.mean()),
        "power_infnorm": [],
    }
    P = np.eye(M)
    for n in range(1, nMax + 1):
        P = P @ T
        out["power_infnorm"].append([n, inf_norm(P)])
    print(f"c={c} M={M} N={N}")
    print(f"  rho(T~)={out['rho_T']:.4f}  rho(T_A)={out['rho_TA']:.4f}  "
          f"rho(T_B)={out['rho_TB']:.4f}  rho(|T~|)={out['rho_abs']:.4f}")
    print(f"  ||T~||_inf={out['infnorm_T']:.4f}  ||T_A||={out['infnorm_TA']:.4f}  "
          f"||T_B||={out['infnorm_TB']:.4f}  |||T~|||={out['infnorm_abs']:.4f}")
    print(f"  |T~| rowsum: min={out['rowsum_forJ_min']:.3f} "
          f"mean={out['rowsum_forJ_mean']:.3f} max={out['rowsum_forJ_max']:.3f}")
    print("  n : ||T~^n||_inf")
    for n, v in out["power_infnorm"]:
        flag = "  <-- <1" if v < 1.0 else ""
        print(f"  {n:2d}: {v:.5f}{flag}")
    p = out_path("finiten", "census_power_norm.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

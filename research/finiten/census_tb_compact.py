# -*- coding: utf-8 -*-
"""R618d: TBabs 紧性检验（奇异值衰减）+ T~ 本质谱 vs 离散谱分解。

框架: T~ = M_{p_A} - TBabs。若 TBabs 紧(奇异值 σ_k→0), 则 σ_ess(T~)=σ_ess(M_{p_A})=[0,sup_ess p_A]。
本脚本测: ① TBabs 奇异值衰减(是否紧/HS) ② TA 的对角 p_A 与其"谱=值域"的对照
         ③ T~ = M_{p_A}-TBabs 的谱 vs sup_ess p_A 的对照。
用法: python research/finiten/census_tb_compact.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum
from research.finiten.census_j_convention import census_j


def build_blocks(rng, c, M, N, iters):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    TA = np.zeros((M, M)); TBneg = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        pos = J > 0; neg = J < 0
        np.add.at(TA, (bout_rep[pos], boxchild[pos]), J[pos])
        np.add.at(TBneg, (bout_rep[neg], boxchild[neg]), J[neg])
        np.add.at(cnt, bout, 1.0)
    TA = TA / np.maximum(cnt[:, None], 1.0)
    TBabs = -TBneg / np.maximum(cnt[:, None], 1.0)
    return TA, TBabs, edge_vals


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    rng = np.random.default_rng(0)
    print(f"building c={c} M={M} ...")
    TA, TBabs, edge_vals = build_blocks(rng, c, M, N, 120)

    # ① TBabs 奇异值衰减
    s = np.linalg.svd(TBabs, compute_uv=False)
    print("\n=== TBabs 奇异值衰减 ===")
    print(f"  σ1={s[0]:.4f} σ2={s[1]:.4f} σ5={s[4]:.4f} σ10={s[9]:.4f} σ50={s[49]:.4f} σ100={s[99]:.4f} σ200={s[199]:.4f}")
    # 有效秩 / HS 范数
    hs = np.sqrt((s ** 2).sum())
    print(f"  Hilbert-Schmidt 范数 = {hs:.4f}  谱范数 = {s[0]:.4f}  HS/谱 = {hs/s[0]:.4f} (>1 表示非低秩)")
    # 前 k 奇异值能量占比
    for k in (1, 5, 10, 50, 100):
        print(f"  前 {k} 奇异值能量占比 = {(s[:k]**2).sum()/ (s**2).sum():.4f}")

    # ② TA 的对角性质
    diag = np.diag(TA)
    off = np.abs(TA - np.diag(diag)).sum(axis=1)
    print(f"\n=== TA 对角性质 ===")
    print(f"  对角 p_A: min={diag.min():.4f} max={diag.max():.4f} (sup_ess 应~0.88)")
    print(f"  非对角行和: max={off.max():.4f} (应→0 若 TA≈乘法算子)")
    # ③ TA 谱 vs 对角值
    evA = np.sort(np.linalg.eigvals(TA))[::-1]
    print(f"  ρ(TA)={abs(evA[0]):.4f}  (对照 max diag={diag.max():.4f})")
    # ④ T~ 谱 vs sup_ess p_A
    T = TA - TBabs
    ev = np.sort(np.linalg.eigvals(T))[::-1]
    print(f"\n=== T~ 谱 ===")
    print(f"  ρ(T~)={abs(ev[0]):.4f}  top5={[f'{abs(z):.3f}' for z in ev[:5]]}")

    p = out_path("finiten", "census_tb_compact.json")
    with open(p, "w") as f:
        json.dump({"c": c, "M": M, "tb_hs": float(hs), "tb_s1": float(s[0]),
                   "rho_TA": float(abs(evA[0])), "rho_T": float(abs(ev[0])),
                   "max_diag_pA": float(diag.max())}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R617b: 符号插值 rho(TA - t·TBabs) + 支撑重叠分析（相消机制定位）。

R617 发现: rho(TA)=0.89<1、rho(TBabs)=0.78<1（各自亚临界），rho(TA-TBabs)=0.91<1，
rho(TA+TBabs)=1.36>1。本脚本连续扫 t: rho(TA - t·TBabs)，观察"符号翻转"如何连续地把谱
从 t=-1 的 1.36 压到 t=+1 的 0.91，并测 TA/TBabs 支撑重叠 + 顶本征向量符号相关性。
用法: python research/finiten/census_symbol_interp.py [c] [M] [N] [iters]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build_blocks(rng, c, M, N, iters):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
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
    TBneg = TBneg / np.maximum(cnt[:, None], 1.0)
    return TA, -TBneg, edge_vals


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 120
    rng = np.random.default_rng(0)
    print(f"building c={c} M={M} N={N} ...")
    TA, TBabs, edge_vals = build_blocks(rng, c, M, N, iters)

    print("\n=== 符号插值 rho(TA - t·TBabs) ===")
    interp = {}
    for t in (-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0):
        A = TA - t * TBabs
        ev = np.linalg.eigvals(A)
        r = max(abs(z) for z in ev)
        interp[str(t)] = r
        print(f"  t={t:+.1f}: rho={r:.4f}")

    # 支撑重叠
    supA = (np.abs(TA) > 1e-10).astype(int)
    supB = (np.abs(TBabs) > 1e-10).astype(int)
    inter = int((supA & supB).sum())
    union = int((supA | supB).sum())
    print(f"\n=== 支撑分析 ===")
    print(f"  |sup TA|={supA.sum()}  |sup TBabs|={supB.sum()}  重叠={inter}  并={union}  重叠比={inter/max(union,1):.3f}")

    # 顶本征向量符号相关性
    evA, evecA = np.linalg.eig(TA)
    evB, evecB = np.linalg.eig(TBabs)
    vA = np.real(evecA[:, np.argmax(np.abs(evA))])
    vB = np.real(evecB[:, np.argmax(np.abs(evB))])
    # 取绝对值相关性（符号无关）
    corr = float(np.corrcoef(np.abs(vA), np.abs(vB))[0, 1])
    dot = float(np.abs(np.dot(vA, vB)) / (np.linalg.norm(vA) * np.linalg.norm(vB)))
    print(f"\n=== 顶本征向量 |v| 相关 ===")
    print(f"  corr(|vA|,|vB|)={corr:.4f}  |<vA,vB>|/norm={dot:.4f}")

    res = {"c": c, "M": M, "N": N, "iters": iters,
           "interp_t": interp,
           "support_overlap_ratio": inter / max(union, 1),
           "abs_eigvec_corr": corr, "eigvec_dot": dot}
    p = out_path("finiten", "census_symbol_interp.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

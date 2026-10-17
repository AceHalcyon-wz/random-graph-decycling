# -*- coding: utf-8 -*-
"""R581 census 相图：ρ(C1;c)、天花板 θ_max(c)、序参量 P(d>0)(c) 三曲线。

把 R579/R580 的零散点扩展为完整相图（c∈[1.5,10]），量化一阶相变：
  序参量 P(d>0) 在 c*≈7 跳变（0.32→0.84）+ 天花板 θ_max 从 1/2 随 c 递减 + 谱半径 ρ 穿越 1。
用法: python research/finiten/census_phasediagram.py [N] [M] [burn] [seeds]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def shape_fixed_point(rng, c, N, burn):
    """从 init U(-1,1) 烧入，返回 (d, 形状统计)。"""
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    pos = d[d > 0]
    return {
        "ceiling": float(d.max()),
        "P_pos": float(len(pos) / len(d)),
        "mean": float(d.mean()),
        "mean_pos": float(pos.mean() if len(pos) else 0.0),
    }


def census_rho_matrix(rng, c, N, M, burn, iters):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    T = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        np.add.at(T, (np.repeat(bout, K), box_of[flat]), J)
        np.add.at(cnt, bout, 1.0)
    T = T / np.maximum(cnt[:, None], 1.0)
    return max(abs(z) for z in np.linalg.eigvals(T))


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else (1 << 16)
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    burn = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    nseed = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    cs = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 6.5, 7.0, 7.5, 8.0, 10.0]
    res = {}
    for c in cs:
        rhos, stats = [], []
        for s in range(nseed):
            rng = np.random.default_rng(s)
            rhos.append(census_rho_matrix(rng, c, N, M, burn, iters=100))
            rng = np.random.default_rng(s)
            stats.append(shape_fixed_point(rng, c, N, burn))
        res[str(c)] = {
            "rho": float(np.mean(rhos)), "rho_vals": [float(r) for r in rhos],
            "ceiling": float(np.mean([x["ceiling"] for x in stats])),
            "P_pos": float(np.mean([x["P_pos"] for x in stats])),
            "mean": float(np.mean([x["mean"] for x in stats])),
        }
        print(f"c={c:5}: rho={res[str(c)]['rho']:.4f}  ceiling={res[str(c)]['ceiling']:.3f}  "
              f"P(d>0)={res[str(c)]['P_pos']:.3f}  mean={res[str(c)]['mean']:.3f}")
    p = out_path("finiten", "census_phasediagram.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()

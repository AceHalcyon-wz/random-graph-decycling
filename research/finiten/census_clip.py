# -*- coding: utf-8 -*-
"""R618b: clip 帽原子(δ 截断到 0.5)后重测忠实口径 census 谱 —— 裁决浮点伪原子是否污染 ρ(T~).

D-34: δ'=M 的"max 拷贝"在 S<=1 分支逐位精确拷贝, 冠军值被"单飞"后沿谱系复制, 制造
δ=0.5000000037 型伪原子(c=3 实测 13.7% 粒子同值)。本脚本在 delta_step 后 clip δ 到 [-,0.5],
重测忠实口径 ρ, 对照不 clip 的 0.93-0.95。
用法: python research/finiten/census_clip.py [c] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum
from research.finiten.census_j_convention import census_j


def census_rho_clip(c, conv, N, M, iters, burn, seed, clip):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
        if clip:
            d = np.minimum(d, 0.5)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    g = rng.normal(0.0, 1.0, M)
    g = g / np.linalg.norm(g)
    factors = []
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, conv)
        gchild = g[box_of[flat]]
        sumJ = np.where(K == 0, 0.0, seg_sum(gchild * J, K, starts, N))
        dnew = delta_step(d, flat, starts, K, N)
        if clip:
            dnew = np.minimum(dnew, 0.5)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        acc = np.zeros(M); cnt = np.zeros(M)
        np.add.at(acc, bout, sumJ)
        np.add.at(cnt, bout, 1.0)
        g = acc / np.maximum(cnt, 1.0)
        nrm = np.linalg.norm(g)
        if nrm > 0:
            g = g / nrm
            factors.append(nrm)
    lam = float(np.mean(np.log(factors[-100:])))
    return float(np.exp(lam)), lam


def main():
    c = 3.0
    N = 1 << 17
    for clip in (False, True):
        for seed in (0, 11):
            e, lam = census_rho_clip(c, 'C1', N, 1200, 350, 250, seed, clip)
            print(f"clip={clip} seed={seed}: rho={e:.4f}")
    p = out_path("finiten", "census_clip.json")
    with open(p, "w") as f:
        json.dump({"done": True}, f)
    print("->", p)


if __name__ == "__main__":
    main()

import sys
sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
import json
import numpy as np
from decycling.paths import out as out_path
from research.finiten.bethe_upper_bound import loopy_minsum_bethe
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set
from research.finiten.vchain_gap import edges_of


def ring_theta(k):
    """环化顶点链: hubs a_0..a_{k-1} 成环, 块 i = (a_i, a_{i+1 mod k}) + 3 spokes.
    2-顶点连通（无割点）, 无桥, Δ=6."""
    hub = k
    n = hub + 3 * k
    adj = [[] for _ in range(n)]
    for i in range(k):
        a = i
        b = (i + 1) % k
        for r in range(3):
            w = hub + 3 * i + r
            for h in (a, b):
                adj[h].append(w)
                adj[w].append(h)
    return n, adj


def main():
    rows = {}
    print("== ring (2-connected, no cut vertices) ==")
    print(f"{'k':>2}{'n':>4}{'E0':>3}{'th_min':>8}{'gap':>7}{'gap/k':>7}")
    for k in range(4, 15):
        n, adj = ring_theta(k)
        E0 = optimal_deletion_set(n, edges_of(adj))[0]
        seeds = 200
        ths = []
        for s in range(seeds):
            ths.append(loopy_minsum_bethe(adj, seed=s, damp=0.5, iters=30000)[0])
        thm = min(ths)
        gap = E0 - thm
        rows[k] = dict(n=n, E0=E0, th_min=thm, gap=gap)
        print(f"{k:>2}{n:>4}{E0:>3}{thm:>8.4f}{gap:>7.3f}{gap/k:>7.3f}", flush=True)
    # 收敛性核实: k=12 链的最低能量种子 diff
    from research.finiten.vchain_gap import vertex_chain_theta
    n, adj = vertex_chain_theta(12)
    best = (1e9, None)
    for s in range(60):
        E, diff, nit = loopy_minsum_bethe(adj, seed=s, damp=0.5, iters=30000)
        if E < best[0]:
            best = (E, (diff, nit))
    print('chain k=12: best E over 60 seeds =', best[0], ' diff/nit =', best[1])
    with open(out_path("finiten", "ring_gap.json"), "w") as f:
        json.dump(rows, f, indent=1)
    print('-> ring_gap.json')


if __name__ == '__main__':
    main()

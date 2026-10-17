# -*- coding: utf-8 -*-
"""R1288: finite-n measurements for the X7 (zero-temperature interpolation) interface.

Quantities (all exact brute force for n <= 18; f_pf scanned from r = n downward,
which is cheap because f_pf/n ~ 1 - theta_RS(3) ~ 0.865):
 (M1) same-graph split defect:  Y = f_pf(G[V1]) + f_pf(G[V2]) - f_pf(G) >= 0  (R1287a)
 (M2) density-conversion defect: E f_pf(G(m, c/N)) / m  -  E f_pf(G(m, c/m)) / m  >= 0 ?
 (M3) ensemble block comparison: mean f_pf(G(N,c/N))/N  vs  (mean f_pf(G(m,c/m)) *2)/N
Convention: edge-wise ER G(n, p), p = c/n.  n1 = n2 = N//2.

ASCII only.  Run: python research/r1288_x7_ensemble.py
"""
import itertools
import json
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def is_pf(n, edges, A_mask):
    """pseudoforest check for vertex subset given as bitmask."""
    par = {}

    def find(x):
        r = x
        while par[r] != r:
            r = par[r]
        while par[x] != r:
            par[x], x = r, par[x]
        return r

    vs = [v for v in range(n) if (A_mask >> v) & 1]
    for v in vs:
        par[v] = v
    for (i, j) in edges:
        if ((A_mask >> i) & 1) and ((A_mask >> j) & 1):
            ri, rj = find(i), find(j)
            if ri != rj:
                par[ri] = rj
    deg = {}
    for (i, j) in edges:
        if ((A_mask >> i) & 1) and ((A_mask >> j) & 1):
            r = find(i)
            deg[r] = deg.get(r, 0) + 1
    cnt = {}
    for v in vs:
        r = find(v)
        cnt[r] = cnt.get(r, 0) + 1
    for r, c in cnt.items():
        if deg.get(r, 0) > c:
            return False
    return True


def f_pf_of(n, edges):
    """max |A| with G[A] pseudoforest; scan r from n downward (cheap near the top)."""
    for r in range(n, -1, -1):
        for A in itertools.combinations(range(n), r):
            m = 0
            for v in A:
                m |= 1 << v
            if is_pf(n, edges, m):
                return r
    return 0


def sample_er(n, p, rng):
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                edges.append((i, j))
    return edges


def induced(n, edges, vs):
    idx = {v: k for k, v in enumerate(vs)}
    return [(idx[i], idx[j]) for (i, j) in edges if i in idx and j in idx]


def main():
    rng = random.Random(20261007)
    c = 3.0
    out = {"round": "R1288", "date": "2026-10-07", "c": c, "M1": [], "M2": [], "M3": []}

    # (M1) + (M3): N in {12,14,16}
    for N in (12, 14, 16):
        n1 = N // 2
        vals = []
        for sd in range(40):
            G = sample_er(N, c / N, rng)
            fN = f_pf_of(N, G)
            perm = list(range(N))
            rng.shuffle(perm)
            V1, V2 = set(perm[:n1]), set(perm[n1:])
            f1 = f_pf_of(n1, induced(N, G, sorted(V1)))
            f2 = f_pf_of(N - n1, induced(N, G, sorted(V2)))
            vals.append((fN, f1, f2, f1 + f2 - fN))
        mn = sum(v[0] for v in vals) / len(vals)
        m12 = sum(v[1] + v[2] for v in vals) / len(vals)
        Y = [v[3] for v in vals]
        out["M1"].append(dict(N=N, seeds=len(vals), mean_fN_over_N=mn / N,
                              mean_blocks_over_N=m12 / N,
                              mean_Y=sum(Y) / len(Y), max_Y=max(Y), min_Y=min(Y),
                              frac_Y_zero=sum(1 for y in Y if y == 0) / len(Y)))
        print("[M1] N=%d  fN/N=%.4f (blocks)/N=%.4f  Y: mean=%.3f max=%d zero%%=%.2f"
              % (N, mn / N, m12 / N, sum(Y) / len(Y), max(Y),
                 100 * sum(1 for y in Y if y == 0) / len(Y)), flush=True)

    # (M2): conversion defect at fixed m: E f_pf / m  at density c/N (sparse) vs c/m (own)
    for m in (6, 8):
        for N in (16,):
            dense = []
            sparse = []
            for sd in range(120):
                Gd = sample_er(m, c / m, rng)
                Gs = sample_er(m, c / N, rng)
                dense.append(f_pf_of(m, Gd))
                sparse.append(f_pf_of(m, Gs))
            md = sum(dense) / len(dense)
            ms = sum(sparse) / len(sparse)
            out["M2"].append(dict(m=m, N=N, mean_f_dense_over_m=md / m,
                                  mean_f_sparse_over_m=ms / m,
                                  conv_defect=(ms - md) / m))
            print("[M2] m=%d N=%d  f/m dense=%.4f sparse=%.4f  defect=%.4f"
                  % (m, N, md / m, ms / m, (ms - md) / m), flush=True)

    # (M3): ensemble block comparison at natural densities: two m-graphs vs one 2m-graph
    for m in (8,):
        f_m = []
        for sd in range(120):
            f_m.append(f_pf_of(m, sample_er(m, c / m, rng)))
        f_2m = []
        for sd in range(40):
            f_2m.append(f_pf_of(2 * m, sample_er(2 * m, c / (2 * m), rng)))
        mean_m = sum(f_m) / len(f_m)
        mean_2m = sum(f_2m) / len(f_2m)
        out["M3"].append(dict(m=m, mean_f_m_over_m=mean_m / m,
                              mean_f_2m_over_2m=mean_2m / (2 * m),
                              deficit_per_vertex=(mean_2m - 2 * mean_m) / (2 * m)))
        print("[M3] m=%d: (2 blocks)/2m=%.4f  full/2m=%.4f  deficit/vertex=%+.4f"
              % (m, (2 * mean_m) / (2 * m), mean_2m / (2 * m),
                 (mean_2m - 2 * mean_m) / (2 * m)), flush=True)

    p = ROOT / "decycling_results" / "finiten" / "r1288_x7_ensemble.json"
    p.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R1292c: n=6 全域"无好 g"扫描 (后台任务).

目的: 判定 R1292 归纳链修订所需的分类事实 ——
  "无好 g"(min_g C > 0) 的 (简单图, a, b, e, 权重) 配置在 n=6 上的分布;
  已知 n=4 仅 diamond 的 [(a,b)=缺边端, e=对边] 组合 (16/20 权重命中);
  n=5 全类零命中.  本扫描把该事实延伸到 n=6 全部 112 个连通图.

实现: 快速 X 枚举 (只枚 |F| <= n-1 的无环子集), 与 r1292_digon_gate.X_value
      逐位对照门 (n<=5 随机图) 后启用.  ASCII only (D-79).
用法: python research/r1292c_scan6.py  (后台: > logs/r1292c_scan6.log 2>&1)
"""
import itertools
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402

import networkx as nx


def forest_list_fast(n, edges):
    """所有无环边子集 (只枚 <= n-1 条边的子集)."""
    m = len(edges)
    out = []
    for sz in range(0, n):  # 0..n-1
        for comb in itertools.combinations(range(m), sz):
            par = list(range(n))

            def find(x):
                while par[x] != x:
                    x = par[x]
                return x

            ok = True
            for i in comb:
                u, v = edges[i]
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
            if ok:
                out.append((comb, tuple(par)))
    return out


def X_fast(n, edges, e_idx, a, b, W, forests):
    z1 = z0 = b1 = b0 = 0
    for comb, par in forests:
        w = 1
        for i in comb:
            w *= W[i]

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        s = 1 if e_idx in comb else 0
        conn = find(a) == find(b)
        if s:
            if conn:
                b1 += w
            else:
                z1 += w
        else:
            if conn:
                b0 += w
            else:
                z0 += w
    return z1 * b0 - z0 * b1


def gate():
    """n<=5 随机图上与参考实现对照."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from research.r1292_digon_gate import X_value, forest_masks_and_conn
    rng = random.Random(99)
    bad = 0
    for _ in range(60):
        n = rng.choice([4, 5])
        m = rng.randint(3, 6)
        E = []
        for _ in range(m):
            u, v = rng.randrange(n), rng.randrange(n)
            if u == v:
                v = (v + 1) % n
            E.append((u, v))
        e = rng.randrange(m)
        a, b = rng.sample(range(n), 2)
        W = [rng.randint(1, 4) for _ in range(m)]
        fl = forest_list_fast(n, E)
        x1 = X_fast(n, E, e, a, b, W, fl)
        x2 = X_value(n, [(u, v, None) for u, v in E], e, a, b,
                     [Fraction(w) for w in W], forest_masks_and_conn(n, [(u, v, None) for u, v in E]))
        if x1 != x2:
            bad += 1
            print("GATE-FAIL", n, E, e, a, b, W, x1, x2, flush=True)
    print("gate: bad =", bad, flush=True)
    return bad == 0


def C_fast(n, E, e, g, a, b, W, fcache):
    """C = X(N)|_{wg=1} - X(N-g) - X(N/g), 收缩后终端重映射 (D-119)."""
    m = len(E)
    W1 = list(W)
    W1[g] = 1
    fl0 = fcache[("all",)]
    x0 = X_fast(n, E, e, a, b, W1, fl0)
    keep = [k for k in range(m) if k != g]
    E1 = [E[k] for k in keep]
    e1 = e if e < g else e - 1
    Wk = [W[k] for k in keep]
    fl1 = fcache[("del", g)]
    x1 = X_fast(n, E1, e1, a, b, Wk, fl1)
    u, v = E[g]
    a2 = u if a == v else a
    b2 = u if b == v else b
    E2 = []
    for k in keep:
        p, q = E[k]
        p2 = u if p == v else p
        q2 = u if q == v else q
        E2.append((p2, q2))
    fl2 = fcache[("con", g)]
    x2 = X_fast(n, E2, e1, a2, b2, Wk, fl2)
    return x0 - x1 - x2


def main():
    t0 = time.time()
    n_graph = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    n_wsets = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    if not gate():
        print("GATE FAILED - abort", flush=True)
        return 1
    atlas = nx.graph_atlas_g()
    g6 = [G for G in atlas if G.number_of_nodes() == n_graph and nx.is_connected(G)]
    print(f"n={n_graph} connected graphs:", len(g6), " weight-sets:", n_wsets, flush=True)
    rng = random.Random(42)
    allhits = []
    for idx, G in enumerate(g6):
        E = sorted(tuple(sorted(e)) for e in G.edges())
        n, m = n_graph, len(E)
        if m < 4:
            continue
        Wsets = [[1] * m]
        for _ in range(n_wsets - 1):
            Wsets.append([rng.randint(1, 5) for _ in range(m)])
        # forest caches per subgraph
        fcache = {("all",): forest_list_fast(n, E)}
        for g in range(m):
            keep = [k for k in range(m) if k != g]
            E1 = [E[k] for k in keep]
            fcache[("del", g)] = forest_list_fast(n, E1)
            u, v = E[g]
            E2 = []
            for k in keep:
                p, q = E[k]
                p2 = u if p == v else p
                q2 = u if q == v else q
                E2.append((p2, q2))
            fcache[("con", g)] = forest_list_fast(n, E2)
        for wi, W in enumerate(Wsets):
            combos = [(a, b, e)
                      for (a, b) in itertools.combinations(range(n), 2)
                      for e in range(m)]
            if m > 15:
                rng.shuffle(combos)
                combos = combos[:150]  # 高 m 图降采样 (森林枚举 C(m,<=n-1) 爆炸)
            for (a, b, e) in combos:
                allpos = True
                Cs = []
                for g in range(m):
                    if g == e:
                        continue
                    C = C_fast(n, E, e, g, a, b, W, fcache)
                    Cs.append(C)
                    if C <= 0:
                        allpos = False
                        break
                if allpos:
                    allhits.append({"graph": [list(x) for x in E], "m": m, "wset": wi,
                                    "a": a, "b": b, "e": list(E[e]),
                                    "weights": W, "C_pos": [str(c) for c in Cs]})
                    print("NO-GOOD-G:", allhits[-1], flush=True)
        if (idx + 1) % 20 == 0:
            print(f"  ... {idx+1}/{len(g6)} graphs done, hits={len(allhits)}, "
                  f"elapsed={time.time()-t0:.0f}s", flush=True)
    data = {"scan": f"n={n_graph} all connected graphs, no-good-g configs, {n_wsets} weight-sets",
            "count": len(allhits), "hits": allhits,
            "elapsed_s": round(time.time() - t0, 1)}
    fname = f"r1292c_scan{n_graph}.json" if n_wsets <= 2 else f"r1292c_scan{n_graph}_{n_wsets}w.json"
    p = out("finiten", fname)
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("hits:", len(allhits), " saved:", p, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

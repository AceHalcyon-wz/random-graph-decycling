# -*- coding: utf-8 -*-
"""R1511-B: 用 R1510-C 的划分对 DP 引擎做 (CS) 结构普查（Lead 侧探针）。

探针（全部整数精确）：
  P1. kernel 区（min deg >=3、2<=r<=n-4）上 S<=0 与 Delta<=0 是否成立？
  P2. Delta = c_SI - c_PT1 - c_PT2 - c_T1T2 的符号分布；S + c_PP 的符号。
  P3. 层结构：comps(A)+comps(B)=L 的实际分解（对 S<0 的极端例）。
  P4. 输出用于反推恒等式的 (n,m,tri)->(S,Delta,cPS,cPP,cSI,cT1T2) 表。
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1510c_engine import pi_dp, eval_all_triples, stats_from_pi  # noqa: E402


def dump(n, edges, triples=None, tag=""):
    pi_list, table, peak = pi_dp(n, edges)
    res = eval_all_triples(n, pi_list, table, triples)
    out = []
    for r in res:
        out.append({k: r[k] for k in ("g", "a", "b", "S", "delta", "cPS", "cPP",
                                      "cSI", "cT1T2")})
    return out, peak


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "cubic"
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 2026)
    if mode == "cubic":
        import networkx as nx
        n = int(sys.argv[3]) if len(sys.argv) > 3 else 10
        ntr = int(sys.argv[4]) if len(sys.argv) > 4 else 6
        maxD = (-10**9, None)
        maxS = (-10**9, None)
        posS = 0
        posD = 0
        tot = 0
        Ssum = 0
        for gi in range(ntr):
            G = nx.random_regular_graph(3, n, seed=rng.randrange(10**9))
            E = [tuple(sorted(e)) for e in G.edges()]
            rows, peak = dump(n, E)
            for r in rows:
                tot += 1
                if r["S"] > 0:
                    posS += 1
                    print("S>0", n, E, r)
                if r["delta"] > 0:
                    posD += 1
                if r["delta"] > maxD[0]:
                    maxD = (r["delta"], (n, E, r["g"], r["a"], r["b"]))
                if r["S"] > maxS[0]:
                    maxS = (r["S"], (n, E, r["g"], r["a"], r["b"]))
                Ssum += r["S"]
            print(f"  n={n} g#{gi} m={len(E)} peak={peak}")
        print(f"cubic n={n}: tot={tot} posS={posS} posD={posD} maxD={maxD[0]} maxS={maxS[0]}")
    elif mode == "deg":
        import networkx as nx
        d = int(sys.argv[3]) if len(sys.argv) > 3 else 4
        n = int(sys.argv[4]) if len(sys.argv) > 4 else 10
        ntr = int(sys.argv[5]) if len(sys.argv) > 5 else 5
        maxD = (-10**9, None)
        posS = posD = tot = 0
        for gi in range(ntr):
            G = nx.random_regular_graph(d, n, seed=rng.randrange(10**9))
            E = [tuple(sorted(e)) for e in G.edges()]
            rows, peak = dump(n, E)
            for r in rows:
                tot += 1
                if r["S"] > 0:
                    posS += 1
                    print("S>0", n, E, r)
                if r["delta"] > 0:
                    posD += 1
                    if r["delta"] > maxD[0]:
                        maxD = (r["delta"], (n, E, r["g"], r["a"], r["b"]))
            print(f"  d={d} n={n} g#{gi} m={len(E)} peak={peak}")
        print(f"reg d={d} n={n}: tot={tot} posS={posS} posD={posD} maxD={maxD[0]}")
    elif mode == "scan":
        # 随机图：n, m 网格；统计 S<=0 与 Delta<=0 的边界
        import networkx as nx
        for n in (8, 10, 12):
            for m in range(n, 2 * n - 2):
                posS = posD = tot = 0
                worstS = 0
                worstD = -10**9
                for gi in range(3):
                    E = set()
                    while len(E) < m:
                        u, v = rng.sample(range(n), 2)
                        E.add((min(u, v), max(u, v)))
                    E = sorted(E)
                    rows, _ = dump(n, E)
                    for r in rows:
                        tot += 1
                        posS += r["S"] > 0
                        posD += r["delta"] > 0
                        worstS = max(worstS, r["S"])
                        worstD = max(worstD, r["delta"])
                print(f"n={n} m={m} r={m-n+1}: tot={tot} posS={posS} posD={posD} maxS={worstS} maxD={worstD}")
    elif mode == "named":
        K4 = list(itertools.combinations(range(4), 2))
        K5 = list(itertools.combinations(range(5), 2))
        K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
        Q3 = sorted({tuple(sorted((i, i ^ (1 << k)))) for i in range(8) for k in range(3)})
        Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
               (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
        cases = [("K4", 4, K4), ("K5", 5, K5), ("K33", 6, K33), ("Q3", 8, Q3), ("Pet", 10, Pet)]
        for name, n, E in cases:
            rows, peak = dump(n, E)
            mx = max(r["S"] for r in rows)
            md = max(r["delta"] for r in rows)
            mn = min(r["S"] for r in rows)
            print(f"{name} n={n} m={len(E)} peak={peak} S range [{mn},{mx}] maxDelta={md}")


if __name__ == "__main__":
    main()
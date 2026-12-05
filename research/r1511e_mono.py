# -*- coding: utf-8 -*-
"""R1511-E: 「加终端边单调性」S(U+{g,a}) >= S(U) 的大规模判决（Lead 侧关键引理候选）。

若成立 ⟹ 爬升引理 GAP-61 有显式选边 e={g,a} ⟹ (CS) 归约到 m>=2n-3（已证 S=0）
⟹ (CS) 立即成立 ⟹ D>=_coeff 0 ⟹ 相邻对 Kahn 全 fugacity。
本脚本用 R1510-C 的划分对 DP（已验证）判决，覆盖：简单图 / 多重图 / 有平行 ga 边。
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1510c_engine import pi_dp, eval_all_triples  # noqa: E402


def Svals(n, edges, tris=None):
    if not edges:
        return {(g, a, b): 0 for (g, a, b) in (tris or [])}
    pi_list, table, _ = pi_dp(n, edges)
    res = eval_all_triples(n, pi_list, table, tris)
    return {(r["g"], r["a"], r["b"]): r["S"] for r in res}


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "rand"
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 99)
    if mode == "rand":
        ntr = int(sys.argv[3]) if len(sys.argv) > 3 else 200
        bad = 0
        mind = 10**9
        worst = None
        tot = 0
        for t in range(ntr):
            n = rng.choice([5, 6, 7, 8])
            m = rng.randint(n - 2, min(2 * n - 2, n * (n - 1) // 2 + 2))
            E = []
            for _ in range(m):
                u, v = rng.sample(range(n), 2)
                E.append((min(u, v), max(u, v)))
            E = sorted(E)
            # 随机若干三元组（可含重合）
            tris = []
            for _ in range(6):
                tris.append(tuple(rng.sample(range(n), 3)))
            s0 = Svals(n, E, tris)
            for tri in tris:
                g, a, b = tri
                E1 = sorted(E + [(min(g, a), max(g, a))])
                s1 = Svals(n, E1, [tri])[tri]
                d = s1 - s0[tri]
                tot += 1
                if d < mind:
                    mind = d
                    worst = (n, E, tri, s0[tri], s1)
                if d < 0:
                    bad += 1
                    print("NEG D", n, E, tri, s0[tri], s1, flush=True)
        print(f"rand: {tot} checks, negative={bad}, min_deltaS={mind} worst={worst}")
    elif mode == "dense":
        # 覆盖 m 全范围（含 m>=2n-3 平凡区）与多重图
        bad = 0
        mind = 10**9
        tot = 0
        worst = None
        for n in (5, 6, 7, 8):
            for m in range(n - 1, 2 * n):
                for t2 in range(4):
                    E = []
                    for _ in range(m):
                        u, v = rng.sample(range(n), 2)
                        E.append((min(u, v), max(u, v)))
                    tris = [tuple(rng.sample(range(n), 3)) for _ in range(4)]
                    s0 = Svals(n, E, tris)
                    for tri in tris:
                        g, a, b = tri
                        E1 = sorted(E + [(min(g, a), max(g, a))])
                        s1 = Svals(n, E1, [tri])[tri]
                        d = s1 - s0[tri]
                        tot += 1
                        if d < mind:
                            mind = d
                            worst = (n, m, E, tri, s0[tri], s1)
                        if d < 0:
                            bad += 1
                            print("NEG D", n, m, E, tri, s0[tri], s1, flush=True)
        print(f"dense: {tot} checks, negative={bad}, min_deltaS={mind} worst={worst}")
    elif mode == "bh":
        # 暴力枚举 S 的正负与 delta 的组成，判决 (T2,S)/(S,I) 负项是否被正项吸收
        import networkx as nx
        from r1511a_split_lab import S_buckets
        mind = 10**9
        tot = 0
        bad = 0
        for n, E, G in []:
            pass
        for t in range(120):
            n = rng.choice([5, 6, 7])
            m = rng.randint(n - 1, 2 * n - 2)
            E = sorted({tuple(sorted(rng.sample(range(n), 2))) for _ in range(m)})
            tri = tuple(rng.sample(range(n), 3))
            g, a, b = tri
            s0, C0, _ = S_buckets(n, E, g, a, b)
            E1 = sorted(E + [(min(g, a), max(g, a))])
            s1, C1, _ = S_buckets(n, E1, g, a, b)
            d = s1 - s0
            tot += 1
            if d < mind:
                mind = d
            if d < 0:
                bad += 1
                print("NEG", n, E, tri, s0, s1, flush=True)
        print(f"bh: {tot} checks negative={bad} min={mind}")


if __name__ == "__main__":
    main()
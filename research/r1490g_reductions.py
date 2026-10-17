# -*- coding: utf-8 -*-
"""
R1490-G 判决：三条归约恒等式的精确检验
 (L1) 非终端叶 v（边 e）：S(U) = 2·S(U-e)
 (L2) 非终端 2 价 v（边 e1=vu1, e2=vu2）：S(U) = S(U*) + S(U-v)，U* = (U-v)+{u1u2}
 (L3) 非终端平行对（u,v 间恰两条平行边，u,v 皆非终端）：S(U) = 2·S(U - {e1,e2} 后再并 u,v)
"""
from __future__ import annotations
import itertools
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490e2_big_probe import solve  # noqa: E402


def relabel_map(edges, old2new):
    return [(old2new[u], old2new[v]) for (u, v) in edges]


def test_L1(rng, trials=300):
    bad = 0
    tested = 0
    for _ in range(trials):
        n = rng.randint(4, 6)
        m = rng.randint(2, min(10, n * (n - 1) // 2))
        E = set()
        while len(E) < m:
            u, v = rng.sample(range(n), 2)
            E.add((min(u, v), max(u, v)))
        E = sorted(E)
        deg = [0] * n
        for u, v in E:
            deg[u] += 1
            deg[v] += 1
        g, a, b = rng.sample(range(n), 3)
        cand = [v for v in range(n) if v not in (g, a, b) and deg[v] == 1]
        if not cand:
            continue
        v = cand[0]
        e = next(e for e in E if v in e)
        U1 = [x for x in E if x != e]
        S1, _ = solve(n, U1, g, a, b)  # v 成为孤立点，无影响
        S0, _ = solve(n, E, g, a, b)
        tested += 1
        if S0 != 2 * S1:
            bad += 1
            print("  L1 FAIL", n, E, (g, a, b), v, S0, 2 * S1)
    print(f"L1: tested={tested} fail={bad}")


def test_L2(rng, trials=300):
    bad = 0
    tested = 0
    for _ in range(trials):
        n = rng.randint(4, 6)
        m = rng.randint(3, min(10, n * (n - 1) // 2))
        E = set()
        while len(E) < m:
            u, v = rng.sample(range(n), 2)
            E.add((min(u, v), max(u, v)))
        E = sorted(E)
        deg = [0] * n
        for u, v in E:
            deg[u] += 1
            deg[v] += 1
        g, a, b = rng.sample(range(n), 3)
        cand = [v for v in range(n) if v not in (g, a, b) and deg[v] == 2]
        if not cand:
            continue
        v = cand[0]
        inc = [e for e in E if v in e]
        u1 = inc[0][0] if inc[0][1] == v else inc[0][1]
        u2 = inc[1][0] if inc[1][1] == v else inc[1][1]
        S0, _ = solve(n, E, g, a, b)
        # U-v：去掉 v 与两条边
        Uv = [e for e in E if v not in e]
        Sv, _ = solve(n, Uv, g, a, b)
        # U*：U-v + 新边 u1u2（顶点集不变，v 孤立）
        Us = Uv + [(min(u1, u2), max(u1, u2))]
        Ss, _ = solve(n, Us, g, a, b)
        tested += 1
        if S0 != Ss + Sv:
            bad += 1
            print("  L2 FAIL", n, E, (g, a, b), v, "S0,S*,Sv=", S0, Ss, Sv)
    print(f"L2: tested={tested} fail={bad}")


def test_L3(rng, trials=300):
    bad = 0
    tested = 0
    for _ in range(trials):
        n = rng.randint(4, 6)
        # 构造带平行对的图
        E = [(0, 1), (0, 1)]
        extra = set()
        while len(extra) < rng.randint(2, 6):
            u, v = rng.sample(range(n), 2)
            extra.add((min(u, v), max(u, v)))
        E = E + sorted(extra)
        g, a, b = rng.sample(range(n), 3)
        if 0 in (g, a, b) or 1 in (g, a, b):
            continue
        S0, _ = solve(n, E, g, a, b)
        # 期望：S(U) = 2 * S(contract 0,1 并去掉两条平行边)
        # 用重标号：0,1 合并为 0
        mp = {i: i for i in range(n)}
        mp[1] = 0
        Uc = []
        for (u, v) in E:
            if (u, v) in [(0, 1), (1, 0)]:
                continue
            uu, vv = mp[u], mp[v]
            if uu == vv:
                continue  # 自环丢弃（不应出现于 U 型边集）
            Uc.append((min(uu, vv), max(uu, vv)))
        # 顶点数变为 n-1，需要压缩标号
        used = sorted({x for e in Uc for x in e})
        ren = {x: i for i, x in enumerate(used)}
        Uc2 = [(ren[u], ren[v]) for (u, v) in Uc]
        g2, a2, b2 = ren[mp[g]], ren[mp[a]], ren[mp[b]]
        Sc, _ = solve(len(used), Uc2, g2, a2, b2)
        tested += 1
        if S0 != 2 * Sc:
            bad += 1
            print("  L3 FAIL", n, E, (g, a, b), "S0,2Sc=", S0, 2 * Sc)
    print(f"L3: tested={tested} fail={bad}")


if __name__ == "__main__":
    rng = random.Random(7)
    test_L1(rng)
    test_L2(rng)
    test_L3(rng)

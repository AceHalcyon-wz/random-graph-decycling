# -*- coding: utf-8 -*-
"""
R1490-M：收缩归约（R1490-A）的机器门 —— 修正版。
对随机小图 N 与随机 ν=2·1_B+1·1_U：
  (i) 若某 U-边两端落在同一 B-分量（收缩后为环）⟹ ν 不可行，左侧计 0（断言）；
  (ii) 否则  #{(F,G): ν_F+ν_G=ν, (τ(F),τ(G))=(π,σ)}  ==  #{(A,Ā) 双森林于 N/B, (τ(A),τ(Ā))=(π,σ)}。
逐 (π,σ) 精确整数对表（Fraction-free，纯计数）。
"""
from __future__ import annotations
import itertools
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490e2_big_probe import RollbackDSU  # noqa: E402


def typ(dsu, g, a, b):
    x = dsu.find(g) == dsu.find(a)
    y = dsu.find(g) == dsu.find(b)
    z = dsu.find(a) == dsu.find(b)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def colorings(n, edges, g, a, b):
    m = len(edges)
    dA, dB = RollbackDSU(n), RollbackDSU(n)
    cnt = Counter()

    def dfs(i):
        if i == m:
            cnt[(typ(dA, g, a, b), typ(dB, g, a, b))] += 1
            return
        u, v = edges[i]
        s = dA.snapshot()
        if dA.union(u, v):
            dfs(i + 1)
        dA.rollback(s)
        s = dB.snapshot()
        if dB.union(u, v):
            dfs(i + 1)
        dB.rollback(s)

    dfs(0)
    return cnt


def pairs_with_nu(n, edges, g, a, b, nu):
    m = len(edges)
    idx = [i for i in range(m) if nu[i] > 0]
    cnt = Counter()
    choices = [[(i, 3)] if nu[i] == 2 else [(i, 1), (i, 2)] for i in idx]
    for combo in itertools.product(*choices):
        F, G = [], []
        for i, code in combo:
            if code == 3:
                F.append(edges[i]); G.append(edges[i])
            elif code == 1:
                F.append(edges[i])
            else:
                G.append(edges[i])
        ok = True
        for side in (F, G):
            d = RollbackDSU(n)
            for (u, v) in side:
                if not d.union(u, v):
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        dF, dG = RollbackDSU(n), RollbackDSU(n)
        for (u, v) in F: dF.union(u, v)
        for (u, v) in G: dG.union(u, v)
        cnt[(typ(dF, g, a, b), typ(dG, g, a, b))] += 1
    return cnt


def main(trials=500, seed=31337):
    rng = random.Random(seed)
    tests = fails = loops = 0
    for _ in range(trials):
        n = rng.randint(3, 5)
        m = rng.randint(2, min(7, n * (n - 1) // 2))
        E = set()
        while len(E) < m:
            u, v = rng.sample(range(n), 2)
            E.add((min(u, v), max(u, v)))
        E = sorted(E)
        g, a, b = rng.sample(range(n), 3)
        nu = [rng.choice([0, 1, 1, 2]) for _ in range(m)]
        B = [i for i in range(m) if nu[i] == 2]
        d = RollbackDSU(n)
        if not all(d.union(*E[i]) for i in B):
            continue                      # B 非森林 => ν 不可行
        left = pairs_with_nu(n, E, g, a, b, nu)
        Uidx = [i for i in range(m) if nu[i] == 1]
        # 检查 U 边是否为 B-内部边
        d = RollbackDSU(n)
        for i in B:
            d.union(*E[i])
        if any(d.find(E[i][0]) == d.find(E[i][1]) for i in Uidx):
            loops += 1
            if left:
                fails += 1
                print("LOOP-BUT-NONEMPTY", n, E, (g, a, b), nu, dict(left))
            continue
        mp = {}
        for v in range(n):
            r = d.find(v)
            if r not in mp:
                mp[r] = len(mp)
        E2 = [(mp[d.find(E[i][0])], mp[d.find(E[i][1])]) for i in Uidx]
        right = colorings(len(mp), E2, mp[d.find(g)], mp[d.find(a)], mp[d.find(b)])
        tests += 1
        if dict(left) != dict(right):
            fails += 1
            if fails <= 5:
                print("MISMATCH", n, E, (g, a, b), nu, dict(left), dict(right))
    print(f"R1490-A gate: tests={tests}  loop-infeasible={loops}  mismatches={fails}")


if __name__ == "__main__":
    main()

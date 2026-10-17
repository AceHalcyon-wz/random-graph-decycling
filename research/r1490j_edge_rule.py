# -*- coding: utf-8 -*-
"""
R1490-J：找"保证 S(U) <= S(U-e)"的边 e 的结构判据。
统计每条边的属性：是否触 g/a/b、是否在环上、是否为桥、是否在 g 所在 2-连通块等。
"""
from __future__ import annotations
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490e2_big_probe import solve  # noqa: E402


def bridges_and_cycles(n, E):
    """返回每条边是否桥、是否在环上。"""
    m = len(E)
    isbridge = [False] * m
    # 简化：逐边删去看连通性
    def comps(skip):
        p = list(range(n))

        def f(x):
            while p[x] != x:
                p[x] = p[p[x]]
                x = p[x]
            return x
        for i, (u, v) in enumerate(E):
            if i == skip:
                continue
            a, b = f(u), f(v)
            if a != b:
                p[a] = b
        return [f(i) for i in range(n)]
    base = comps(-1)
    for i in range(m):
        c = comps(i)
        # 若删去后某两端点仍连通 -> 在环上
        u, v = E[i]
        isbridge[i] = c[u] != c[v]
    return isbridge


if __name__ == "__main__":
    rng = random.Random(31)
    stats = defaultdict(lambda: [0, 0])  # prop -> [works, total]
    fails = []
    for _ in range(200):
        n = rng.randint(4, 6)
        m = rng.randint(3, min(11, n * (n - 1) // 2 + 2))
        E = []
        for _ in range(m):
            u, v = rng.sample(range(n), 2)
            E.append((u, v))
        g, a, b = rng.sample(range(n), 3)
        S0, _ = solve(n, E, g, a, b)
        br = bridges_and_cycles(n, E)
        anyok = False
        for i, (u, v) in enumerate(E):
            E2 = E[:i] + E[i + 1:]
            Si, _ = solve(n, E2, g, a, b)
            ok = Si >= S0
            props = []
            props.append("touch_g" if g in (u, v) else "no_g")
            props.append("touch_ab" if (a in (u, v) or b in (u, v)) else "no_ab")
            props.append("bridge" if br[i] else "cycle")
            for p in props:
                stats[p][1] += 1
                stats[p][0] += int(ok)
            anyok = anyok or ok
        if not anyok:
            fails.append((n, E, (g, a, b), S0))
    print("edge property -> (works/total, rate)")
    for k in sorted(stats):
        w, t = stats[k]
        print(f"  {k:>10}: {w:>4}/{t:<4} = {w/t:.3f}")
    print("instances with no good edge:", len(fails))

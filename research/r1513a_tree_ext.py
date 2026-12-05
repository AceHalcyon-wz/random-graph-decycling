# -*- coding: utf-8 -*-
"""R1513-A: S 在“终端间挂树”下的变换规律。

已知（R1511/R1512）：
  - U+{x,y}（x,y 终端）=> S(V;x,y,z)=0（任意第三终端 z）。
  - U+{g,z}+{z,a}（z 新顶点，2-路径）=> S(V;g,a,b)=2 S(U;g,a,b)。
  - 同图在 (a;g,b) 口径：待测（预期 = 2*S_a(U)? 数值已知 S=0? 之前只看 g;a,b）。
本脚本系统测 h=1,2,3 路径 + 树附着 + 悬挂点，找变换律。
"""
from __future__ import annotations

import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1510c_engine import pi_dp, eval_all_triples  # noqa: E402


def S_of(n, E, tri):
    pl, tb, _ = pi_dp(n, E)
    return eval_all_triples(n, pl, tb, [tri])[0]["S"]


def gen_conn(rng, n, m, tries=300):
    for _ in range(tries):
        E = []
        for v in range(1, n):
            E.append((rng.randrange(v), v))
        for _ in range(m - (n - 1)):
            u, v = rng.sample(range(n), 2)
            E.append((u, v))
        if len({(min(u, v), max(u, v)) for u, v in E}) < 1:
            continue
        return E
    return None


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "h1"
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 11
    rng = random.Random(seed)
    if mode == "h1":
        # 新顶点 z 悬挂在终端 x（x 取 g 或 a），测 S 变换
        stat = Counter()
        ex = []
        for t in range(60):
            n = rng.choice([5, 6, 7, 8])
            m = rng.randint(n - 1, 2 * n - 4)
            E = gen_conn(rng, n, m)
            if E is None:
                continue
            g, a, b = rng.sample(range(n), 3)
            s0 = S_of(n, E, (g, a, b))
            z = n
            for which, x in (("g", g), ("a", a), ("b", b)):
                s1 = S_of(n + 1, E + [(x, z)], (g, a, b))
                stat[which + ":" + ("eq" if s1 == s0 else ("2x" if s1 == 2 * s0 else "other"))] += 1
                if s1 != s0 and s1 != 2 * s0:
                    ex.append((which, n, E, (g, a, b), s0, s1))
        print("h1 pendant:", dict(stat))
        print("examples other:", ex[:6])
    elif mode == "h2":
        # 路径 g-z-a，全 6 种有序口径（含 z 作为新端点/中间点）
        stat = Counter()
        ex = []
        for t in range(60):
            n = rng.choice([6, 7, 8])
            m = rng.randint(n - 1, 2 * n - 4)
            E = gen_conn(rng, n, m)
            if E is None:
                continue
            g, a, b = rng.sample(range(n), 3)
            z = n
            ge = E + [(g, z), (z, a)]
            s0 = S_of(n, E, (g, a, b))
            s2 = S_of(n + 1, ge, (g, a, b))
            stat["2x" if s2 == 2 * s0 else ("0" if s2 == 0 else "other")] += 1
            if s2 not in (2 * s0, 0):
                ex.append((n, E, (g, a, b), s0, s2))
            # 若 b 也是新顶点？不测
        print("h2:", dict(stat), "examples:", ex[:5])
    elif mode == "h3":
        # 路径 g-z1-z2-a，测 3S?
        stat = Counter()
        ex = []
        for t in range(40):
            n = rng.choice([6, 7])
            m = rng.randint(n - 1, 2 * n - 5)
            E = gen_conn(rng, n, m)
            if E is None:
                continue
            g, a, b = rng.sample(range(n), 3)
            z1, z2 = n, n + 1
            ge = E + [(g, z1), (z1, z2), (z2, a)]
            s0 = S_of(n, E, (g, a, b))
            s3 = S_of(n + 2, ge, (g, a, b))
            stat["3x" if s3 == 3 * s0 else ("2x" if s3 == 2 * s0 else ("0" if s3 == 0 else "other"))] += 1
            ex.append((s0, s3))
        print("h3:", dict(stat), "sample (s0,s3):", ex[:10])
    elif mode == "tree":
        # 树附着：g-z-a 且 z 挂额外叶子 y；或路径内部挂叶子
        stat = Counter()
        for t in range(40):
            n = rng.choice([6, 7])
            m = rng.randint(n - 1, 2 * n - 5)
            E = gen_conn(rng, n, m)
            if E is None:
                continue
            g, a, b = rng.sample(range(n), 3)
            z, y = n, n + 1
            ge = E + [(g, z), (z, a), (z, y)]
            s0 = S_of(n, E, (g, a, b))
            s2 = S_of(n + 2, ge, (g, a, b))
            stat["2x" if s2 == 2 * s0 else ("0" if s2 == 0 else ("4x" if s2 == 4 * s0 else "other"))] += 1
        print("tree(h2+pendant at z):", dict(stat))


if __name__ == "__main__":
    main()
# -*- coding: utf-8 -*-
"""R1513-B: 修剪律 S(U)=2^t S(U_trim) 与“每新顶点因子 2”律的系统检验。

已知：
  - 单顶点叶（非终端）扩展：S(U ∪ {wz}) = 2 S(U)。
  - 2-路径 g-z-a（z 新、非终端）：S = 2 S(U)（60/60）。
  - g-z-a + z-y：S = 4 S(U)（9/9 非零情形）。
测：
  T1 修剪律：随机图加随机悬挂树，S(U) = 2^t S(trim)。
  T2 h=3 路径 g-z1-z2-a：预测 3S(U)?
  T3 星 z 接 g,a,b：预测 2S(U)?
  T4 z 接 g,a 且 z 再接非终端 w：预测 2S(U)?
  T5 z 接 g,a,b 且另加 y 接 z：4S?
  T6 两条路径并联 g-z1-a 与 g-z2-a：?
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


def gen_conn(rng, n, m):
    for _ in range(200):
        E = [(rng.randrange(v), v) for v in range(1, n)]
        for _ in range(max(0, m - (n - 1))):
            u, v = rng.sample(range(n), 2)
            E.append((u, v))
        Es = set((min(u, v), max(u, v)) for u, v in E)
        # 去重并保持连通
        if len(Es) == m and len(Es) >= n - 1:
            return list(Es)
    return None


def trim(n, E, terminals):
    E = [(min(u, v), max(u, v)) for u, v in E]
    deg = [0] * n
    for u, v in E:
        deg[u] += 1
        deg[v] += 1
    alive = set(range(n))
    changed = True
    while changed:
        changed = False
        for v in list(alive):
            if v not in terminals and deg[v] <= 1:
                for u, w in E:
                    if v in (u, w):
                        other = w if u == v else u
                        if other in alive:
                            deg[other] -= 1
                deg[v] = 0
                alive.discard(v)
                changed = True
                break
    remap = {v: i for i, v in enumerate(sorted(alive))}
    E2 = [(remap[u], remap[v]) for u, v in E if u in alive and v in alive]
    return len(alive), E2, remap


def main():
    mode = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    rng = random.Random(seed)
    if mode == "trim":
        bad = 0
        tot = 0
        for t in range(50):
            n = rng.choice([5, 6, 7])
            m = rng.randint(n - 1, n + 2)
            E0 = gen_conn(rng, n, m)
            if E0 is None:
                continue
            g, a, b = rng.sample(range(n), 3)
            # 加悬挂树
            E = list(E0)
            nxt = n
            added = 0
            for _ in range(rng.randint(1, 3)):
                w = rng.randrange(nxt)
                k = rng.randint(1, 2)
                prev = w
                for _ in range(k):
                    E.append((prev, nxt))
                    prev = nxt
                    nxt += 1
                    added += 1
            s_full = S_of(nxt, E, (g, a, b))
            nn, E2, remap = trim(nxt, E, {g, a, b})
            s_trim = S_of(nn, E2, (remap[g], remap[a], remap[b]))
            pred = (2 ** added) * s_trim
            tot += 1
            if s_full != pred:
                bad += 1
                print("MISMATCH", nxt, E, (g, a, b), "full", s_full, "trim", s_trim, "added", added)
        print("trim law: bad", bad, "/", tot)
    elif mode == "h3":
        st = Counter()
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
            tag = "3x" if s3 == 3 * s0 else ("2x" if s3 == 2 * s0 else ("4x" if s3 == 4 * s0 else "other"))
            st[tag] += 1
        print("h3:", dict(st))
    elif mode == "star":
        st = Counter()
        for t in range(40):
            n = rng.choice([6, 7])
            m = rng.randint(n - 1, 2 * n - 5)
            E = gen_conn(rng, n, m)
            if E is None:
                continue
            g, a, b = rng.sample(range(n), 3)
            z = n
            ge = E + [(g, z), (a, z), (b, z)]
            s0 = S_of(n, E, (g, a, b))
            s1 = S_of(n + 1, ge, (g, a, b))
            tag = "2x" if s1 == 2 * s0 else ("0" if s1 == 0 else ("3x" if s1 == 3 * s0 else "other"))
            st[tag] += 1
        print("star z-(g,a,b):", dict(st))
    elif mode == "t4":
        st = Counter()
        for t in range(40):
            n = rng.choice([6, 7])
            m = rng.randint(n - 1, 2 * n - 5)
            E = gen_conn(rng, n, m)
            if E is None:
                continue
            g, a, b = rng.sample(range(n), 3)
            rest = [v for v in range(n) if v not in (g, a, b)]
            if not rest:
                continue
            w = rng.choice(rest)
            z = n
            ge = E + [(g, z), (a, z), (w, z)]
            s0 = S_of(n, E, (g, a, b))
            s1 = S_of(n + 1, ge, (g, a, b))
            tag = "2x" if s1 == 2 * s0 else ("0" if s1 == 0 else "other")
            st[tag] += 1
        print("z-(g,a,w):", dict(st))


if __name__ == "__main__":
    main()
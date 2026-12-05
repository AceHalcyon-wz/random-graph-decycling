# -*- coding: utf-8 -*-
"""R1513-C: 路径插入律的推广与“级数约化”检验。

待检验：
  L1  g-a 路径插入：S(U+P_h(g,a)) = (2^h-2) S(U)（已知 h=2..5 及 h=1 边）。
  L2  g-b 路径、a-b 路径是否同律（因子 2^h-2）。
  L3  终端-非终端路径（端点为 g 与既有非终端 w）插入：比例？
  L4  级数约化：若 U 中 g,a 之间有内部全为度 2 非终端的路径 P_h，
      则 S(U) = (2^h-2) S(U - 内部顶点)。
"""
from __future__ import annotations

import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1510c_engine import pi_dp, eval_all_triples  # noqa: E402


def S_of(n, E, tri):
    # 引擎要求 n > max vertex；E 可能不含最大顶点，故取 max+1
    n = max(n, max(max(u, v) for u, v in E) + 1) if E else n
    pl, tb, _ = pi_dp(n, E)
    return eval_all_triples(n, pl, tb, [tri])[0]["S"]


def gen_conn(rng, n, m):
    for _ in range(200):
        E = [(rng.randrange(v), v) for v in range(1, n)]
        for _ in range(max(0, m - (n - 1))):
            u, v = rng.sample(range(n), 2)
            E.append((u, v))
        Es = set((min(u, v), max(u, v)) for u, v in E)
        if len(Es) == m:
            return list(Es)
    return None


def bases(rng, cnt, nmax=7):
    out = []
    for t in range(600):
        n = rng.choice([5, 6, nmax])
        m = rng.randint(n - 1, n + 2)
        E = gen_conn(rng, n, m)
        if E is None:
            continue
        g, a, b = rng.sample(range(n), 3)
        s = S_of(n, E, (g, a, b))
        if s != 0:
            out.append((n, E, (g, a, b), s))
        if len(out) >= cnt:
            break
    return out


def path_edges(start, end, nstart, h):
    """start -- z1 -- ... -- end，h 条边，返回 (E_new, n_after)"""
    E = []
    prev = start
    nxt = nstart
    for i in range(h - 1):
        E.append((prev, nxt))
        prev = nxt
        nxt += 1
    E.append((prev, end))
    return E, nxt


def main():
    mode = sys.argv[1]
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 17)
    if mode == "pairs":
        bs = bases(rng, 6)
        for (n, E, tri, s0) in bs:
            g, a, b = tri
            row = []
            for (x, y) in ((g, a), (g, b), (a, b)):
                vals = []
                for h in (2, 3, 4):
                    E2, nn = path_edges(x, y, n, h)
                    s = S_of(nn, E + E2, tri)
                    vals.append((h, s, s / s0))
                row.append(((x, y), vals))
            print("base", n, s0, tri)
            for (xy, vals) in row:
                print("  pair", xy, vals)
    elif mode == "term_nonterm":
        bs = bases(rng, 4)
        for (n, E, tri, s0) in bs:
            g, a, b = tri
            nonterms = [v for v in range(n) if v not in (g, a, b)]
            if not nonterms:
                continue
            w = nonterms[0]
            out = []
            for h in (2, 3, 4):
                E2, nn = path_edges(g, w, n, h)
                s = S_of(nn, E + E2, tri)
                out.append((h, s, s / s0))
            print("base", n, s0, tri, "w", w, out)
    elif mode == "series":
        # 级数约化：随机图 U0 + g-a 路径，其内部顶点在 U 中度 2
        bad = 0
        tot = 0
        for t in range(40):
            n = rng.choice([4, 5])
            m = rng.randint(n - 1, n + 1)
            E0 = gen_conn(rng, n, m)
            if E0 is None:
                continue
            g, a, b = rng.sample(range(n), 3)
            h = rng.randint(2, 4)
            E2, nn = path_edges(g, a, n, h)
            U = E0 + E2
            sU = S_of(nn, U, (g, a, b))
            s0 = S_of(n, E0, (g, a, b))
            pred = (2 ** h - 2) * s0
            tot += 1
            if sU != pred:
                bad += 1
                print("SERIES MISMATCH", n, E0, (g, a, b), "h", h, sU, pred)
        print("series reduction: bad", bad, "/", tot)


if __name__ == "__main__":
    main()
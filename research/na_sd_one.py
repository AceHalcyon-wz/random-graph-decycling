# -*- coding: utf-8 -*-
"""STRONG-Delta 判决（单图碎片版）：python research/na_sd_one.py <图序号>
逐图独立进程运行（避免长进程被环境杀）。"""
import sys, itertools, json
from fractions import Fraction as Fr


def forest_sigs(n, edges, special):
    out = []
    m = len(edges)
    for mask in range(1 << m):
        p = list(range(n)); ok = True
        for i in range(m):
            if mask >> i & 1:
                x, y = edges[i]
                while p[x] != x: p[x] = p[p[x]]
                while p[y] != y: p[y] = p[p[y]]
                if p[x] == p[y]: ok = False; break
                p[p[x]] = p[y]
        if ok:
            roots = []
            for s in special:
                z = s
                while p[z] != z: z = p[z]
                roots.append(z)
            out.append((bin(mask).count('1'), tuple(roots)))
    return out


def conv(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: c[i + j] += x * y
    return c


TS = [Fr(1, 100), Fr(1, 20), Fr(1, 10), Fr(1, 4), Fr(1, 2), Fr(2, 3), Fr(1),
      Fr(2), Fr(4), Fr(10), Fr(20), Fr(100), Fr(1000)]

GRAPHS = [
    ('C6', [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]),
    ('K33', [(i, j) for i in range(3) for j in range(3, 6)]),
    ('prism', [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
    ('K4+2pend', [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3), (0, 4), (1, 5)]),
    ('theta0-5', [(0, 1), (0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1)]),
    ('C5+chord', [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]),
    ('K23+edge', [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (0, 1)]),
    ('C3C4share', [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 2)]),
]


def run(idx):
    name, E = GRAPHS[idx]
    sigs = forest_sigs(6, E, list(range(6)))
    m = len(E)
    bad = []
    for S in itertools.combinations(range(6), 4):
        for pr in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
            u, v, a, b = S[pr[0][0]], S[pr[0][1]], S[pr[1][0]], S[pr[1][1]]
            Zx = [0] * (m + 1); Zy = [0] * (m + 1); Zb = [0] * (m + 1); Zl = [0] * (m + 1)
            for e, r in sigs:
                Zl[e] += 1
                X = (r[u] == r[v]); Y = (r[a] == r[b])
                if not X: Zx[e] += 1
                if not Y: Zy[e] += 1
                if not X and not Y:
                    cr = (r[a] == r[u] and r[b] == r[v]) or (r[a] == r[v] and r[b] == r[u])
                    if not cr: Zb[e] += 1
            D = conv(Zx, Zy); AD = conv(Zb, Zl)
            L = max(len(D), len(AD))
            D += [0] * (L - len(D)); AD += [0] * (L - len(AD))
            co = [D[k] - AD[k] for k in range(L)]
            mn = min(sum(Fr(c) * t ** k for k, c in enumerate(co)) for t in TS)
            if mn < 0:
                bad.append(((u, v, a, b), str(mn)))
    return name, len(E), len(sigs), bad


if __name__ == '__main__':
    i = int(sys.argv[1])
    name, m, nf, bad = run(i)
    print(f'[{name:12s}] m={m:2d} 森林={nf:5d} 模式=45 -> ' + ('OK' if not bad else f'**{len(bad)} 违例**: {bad[:2]}'))

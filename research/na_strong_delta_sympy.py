# -*- coding: utf-8 -*-
"""STRONG-Delta 判决（纯 python + Fraction 版，避开 numpy 以免环境 SIGTERM）。

对图 H（6 个特殊点）检验：**所有** 4-终端选取 × 3 配对都满足 Delta(t) >= 0。
实现：每个森林只做一次并查集 -> 6 点连通签名；类权按边数累计为整系数多项式；
再用 13 个精确有理 t 值求值。"""
import itertools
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


def delta_min(sigs, m, term):
    u, v, a, b = term
    Zx = [0] * (m + 1); Zy = [0] * (m + 1); Zb = [0] * (m + 1); Zl = [0] * (m + 1)
    for e, r in sigs:
        Zl[e] += 1
        X = (r[u] == r[v]); Y = (r[a] == r[b])
        if not X: Zx[e] += 1
        if not Y: Zy[e] += 1
        if not X and not Y:
            cr = (r[a] == r[u] and r[b] == r[v]) or (r[a] == r[v] and r[b] == r[u])
            if not cr: Zb[e] += 1
    D = conv(Zx, Zy)
    AD = conv(Zb, Zl)
    if len(D) < len(AD): D += [0] * (len(AD) - len(D))
    if len(AD) < len(D): AD += [0] * (len(D) - len(AD))
    D = [D[k] - AD[k] for k in range(len(D))]
    vals = []
    for t in TS:
        vals.append(sum(Fr(c) * t ** k for k, c in enumerate(D)))
    return min(vals), D


def main():
    import sys
    PR = open('logs/na_strong_progress.txt', 'w', encoding='utf-8')
    def note(s):
        PR.write(s + '\n'); PR.flush()
    note('enter main')
    G = {
        'C6': [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)],
        'K33': [(i, j) for i in range(3) for j in range(3, 6)],
        'prism': [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)],
        'K4+2pend': [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3), (0, 4), (1, 5)],
        'theta0-5': [(0, 1), (0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1)],
        'C5+chord': [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)],
        'K23+edge': [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (0, 1)],
        'C3+C4share': [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 2)],
    }
    allok = True
    for name, E in G.items():
        sigs = forest_sigs(6, E, list(range(6)))
        bad = []
        npat = 0
        for S in itertools.combinations(range(6), 4):
            for pr in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
                term = (S[pr[0][0]], S[pr[0][1]], S[pr[1][0]], S[pr[1][1]])
                npat += 1
                mn, _ = delta_min(sigs, len(E), term)
                if mn < 0:
                    bad.append((term, str(mn)))
        print(f'[{name:12s}] m={len(E):2d} 模式={npat} 森林={len(sigs):5d} -> '
              + ('OK' if not bad else f'**{len(bad)} 违例**: {bad[:2]}'))
        allok = allok and (not bad)
    print('---')
    print('STRONG-Delta 成立（测试集）:', allok)


if __name__ == '__main__':
    main()

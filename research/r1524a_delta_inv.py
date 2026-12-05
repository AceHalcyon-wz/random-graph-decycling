# -*- coding: utf-8 -*-
"""R1524-A: Δ 与图不变量的关系探查。
对随机实例计算：Δ = c_SI - c_T1T2 - c_PT1 - c_PT2，以及 τ=生成树数、c_PS、c_PP、
#valid、S；尝试 Δ/τ、Δ 与 (τ - #桥梁结构量) 的关系，检查是否 Δ 为 τ 的非负整数倍。
"""
import importlib.util, os, random, json, math, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1524a', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

TYPES = ('S', 'T1', 'T2', 'P', 'I')
IDX = {t: i for i, t in enumerate(TYPES)}


def counts(n, E, g, a, b):
    C = [[0] * 5 for _ in range(5)]
    for x in med.enumerate_colorings(n, E):
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        C[IDX[tA]][IDX[tB]] += 1
    return C


def nspanning(n, E):
    """用基尔霍夫矩阵树定理（多重边）。"""
    L = [[0.0] * n for _ in range(n)]
    for (u, v) in E:
        L[u][u] += 1
        L[v][v] += 1
        L[u][v] -= 1
        L[v][u] -= 1
    M = np.array([row[:n - 1] for row in L[:n - 1]])
    return int(round(abs(np.linalg.det(M))))


def rand_multigraph(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    E = allp[:m]
    while len(E) < m:
        u, v = rng.sample(range(n), 2)
        if u > v:
            u, v = v, u
        E.append((u, v))
    return E


def main():
    rng = random.Random(987654321)
    rows = []
    for n in (6, 7, 8):
        for m in (2 * n - 4, 2 * n - 5, 2 * n - 6, 2 * n - 7):
            if m < n:
                continue
            for t in range(4):
                E = rand_multigraph(n, m, rng)
                g, a, b = rng.sample(range(n), 3)
                C = counts(n, E, g, a, b)
                cSI = C[IDX['S']][IDX['I']]
                cT1T2 = C[IDX['T1']][IDX['T2']]
                cPT1 = C[IDX['P']][IDX['T1']]
                cPT2 = C[IDX['P']][IDX['T2']]
                cPS = C[IDX['P']][IDX['S']]
                cPP = C[IDX['P']][IDX['P']]
                D = cSI - cT1T2 - cPT1 - cPT2
                S = D - cPS - cPP
                tau = nspanning(n, E)
                tot = sum(sum(row) for row in C)
                rows.append({'n': n, 'm': m, 'D': D, 'S': S, 'tau': tau,
                             'cPS': cPS, 'cPP': cPP, 'tot': tot,
                             'Dmod_tau': (D % tau) if tau else None,
                             'D_div_tau': (D / tau) if tau else None})
    print('rows', len(rows))
    nz = [r for r in rows if r['D'] != 0]
    print('Delta nonzero', len(nz), 'of', len(rows))
    for r in nz[:25]:
        print(r)
    # 检查 Delta 是否总为 tau 的整数倍
    div = [r for r in rows if r['tau'] and r['D'] % r['tau'] == 0]
    print('D divisible by tau:', len(div), '/', len(rows))
    # D 与 (tot - 2*?) 等关系先看数据
    json.dump(rows, open(os.path.join(HERE, 'r1524a_delta_inv.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1524a_delta_inv.json')


if __name__ == '__main__':
    main()
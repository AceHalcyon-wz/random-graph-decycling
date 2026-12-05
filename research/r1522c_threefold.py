# -*- coding: utf-8 -*-
"""R1522-C: 桶计数的「三对称」检验。
假设 A: c_T1T2 = c_T1P = c_PT2（{T1,T2,P} 三个两两对，无序）
假设 B: c_T1T1 = c_T2T2 = c_PP（三个对角）
假设 C: c_ST1 = c_ST2 = c_SP（S 行）
假设 D: c_T1I = c_T2I = c_PI（I 列）
在 m=2n-4 与 2n-5 随机多重图上检验。
"""
import importlib.util, os, random, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1522c', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

TYPES = ('S', 'T1', 'T2', 'P', 'I')


def counts(n, E, g, a, b):
    C = [[0] * 5 for _ in range(5)]
    for x in med.enumerate_colorings(n, E):
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        C[TYPES.index(tA)][TYPES.index(tB)] += 1
    return C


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
    rng = random.Random(9090)
    agg = collections.Counter()
    bad = collections.Counter()
    examples = []
    for n in (6, 7, 8, 9):
        for m in (2 * n - 4, 2 * n - 5, 2 * n - 3):
            for t in range(6):
                E = rand_multigraph(n, m, rng)
                g, a, b = rng.sample(range(n), 3)
                C = counts(n, E, g, a, b)
                I = lambda t_: TYPES.index(t_)
                # A
                x = (C[I('T1')][I('T2')], C[I('T1')][I('P')], C[I('P')][I('T2')])
                agg['A'] += 1
                if len(set(x)) > 1:
                    bad['A'] += 1
                    if len(examples) < 8:
                        examples.append(('A', n, m, x, E, (g, a, b)))
                # B
                x = (C[I('T1')][I('T1')], C[I('T2')][I('T2')], C[I('P')][I('P')])
                agg['B'] += 1
                if len(set(x)) > 1:
                    bad['B'] += 1
                    if len(examples) < 8:
                        examples.append(('B', n, m, x, E, (g, a, b)))
                # C
                x = (C[I('S')][I('T1')], C[I('S')][I('T2')], C[I('S')][I('P')])
                agg['C'] += 1
                if len(set(x)) > 1:
                    bad['C'] += 1
                    if len(examples) < 8:
                        examples.append(('C', n, m, x, E, (g, a, b)))
                # D
                x = (C[I('T1')][I('I')], C[I('T2')][I('I')], C[I('P')][I('I')])
                agg['D'] += 1
                if len(set(x)) > 1:
                    bad['D'] += 1
                    if len(examples) < 8:
                        examples.append(('D', n, m, x, E, (g, a, b)))
    print('TOTAL', dict(agg))
    print('VIOLATIONS', dict(bad))
    for e in examples:
        print(e)
    json.dump({'total': dict(agg), 'violations': dict(bad),
               'examples': [[e[0], e[1], e[2], e[3]] for e in examples]},
              open(os.path.join(HERE, 'r1522c_threefold.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1522c_threefold.json')


if __name__ == '__main__':
    main()
# -*- coding: utf-8 -*-
"""R1524-B: Δ 与 c_PS 的关系律检验（是否 Δ ∈ {0, c_PS}）。
若成立，则 Δ 侧两条不等式塌缩成一条「Δ 只取端点值」的新经验律。
"""
import importlib.util, os, random, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1524b', os.path.join(HERE, 'r1517a_median.py'))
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
    rng = random.Random(11223344)
    stat = collections.Counter()
    bad = []
    tot = 0
    for n in (6, 7, 8, 9):
        for m in range(n, 2 * n - 2):
            for t in range(4):
                E = rand_multigraph(n, m, rng)
                g, a, b = rng.sample(range(n), 3)
                C = counts(n, E, g, a, b)
                cSI = C[IDX['S']][IDX['I']]
                cT1T2 = C[IDX['T1']][IDX['T2']]
                cPT1 = C[IDX['P']][IDX['T1']]
                cPT2 = C[IDX['P']][IDX['T2']]
                cPS = C[IDX['P']][IDX['S']]
                D = cSI - cT1T2 - cPT1 - cPT2
                tot += 1
                if D == 0:
                    stat['D0'] += 1
                    if cPS == 0:
                        stat['D0_PS0'] += 1
                    else:
                        stat['D0_PSpos'] += 1
                elif D == cPS:
                    stat['D_PS_eq'] += 1
                elif D < 0:
                    stat['Dneg'] += 1
                    bad.append((n, m, D, cPS))
                elif D > cPS:
                    stat['DgtPS'] += 1
                    bad.append((n, m, D, cPS))
                else:
                    stat['mid'] += 1
                    bad.append((n, m, D, cPS, cSI, cT1T2, cPT1, cPT2))
    print('TOTAL', tot)
    print(dict(stat))
    print('violations/examples:', bad[:15])
    json.dump({'total': tot, 'stat': dict(stat), 'ex': bad[:50]},
              open(os.path.join(HERE, 'r1524b_delta_ps.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1524b_delta_ps.json')


if __name__ == '__main__':
    main()
# -*- coding: utf-8 -*-
"""R1522-D: Δ 的分层局部化检验。
对每个 (cA,cB) 单元与每个 cA 层，检验
  D_cell := c_SI[cell] - (c_T1T2 + c_PT1 + c_PT2)[cell] >= 0 ?
  E_cell := c_SI[cell] - (c_T1T2 + c_PT1 + c_PT2 + c_PS)[cell] <= 0 ?
若逐格成立，则 Δ>=0 与 Δ<=c_PS 都是被「层内不等式」蕴含的（局部化证明靶）。
"""
import importlib.util, os, random, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1522d', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

TYPES = ('S', 'T1', 'T2', 'P', 'I')
NEG = {('T1', 'T2'), ('P', 'T1'), ('P', 'T2')}


def cellstats(n, E, g, a, b):
    cells = collections.defaultdict(lambda: collections.Counter())
    for x in med.enumerate_colorings(n, E):
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        cells[(cA, cB)][(tA, tB)] += 1
    out = []
    for cell, cc in cells.items():
        si = cc[('S', 'I')]
        neg = sum(cc[k] for k in NEG)
        ps = cc[('P', 'S')]
        pp = cc[('P', 'P')]
        out.append((cell, si, neg, ps, pp))
    return out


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
    rng = random.Random(777001)
    tot_cells = 0
    bad_D = []
    bad_E = []
    layer_bad_D = []
    layer_bad_E = []
    for n in (6, 7, 8, 9):
        for m in range(n, 2 * n - 1):
            for t in range(4):
                E = rand_multigraph(n, m, rng)
                g, a, b = rng.sample(range(n), 3)
                st = cellstats(n, E, g, a, b)
                tot_cells += len(st)
                by_l = collections.defaultdict(lambda: [0, 0, 0])
                for (cell, si, neg, ps, pp) in st:
                    D = si - neg
                    Ee = si - neg - ps
                    by_l[cell[0]][0] += si
                    by_l[cell[0]][1] += neg
                    by_l[cell[0]][2] += ps
                    if D < 0:
                        bad_D.append((n, m, cell, si, neg, E, (g, a, b)))
                    if Ee > 0:
                        bad_E.append((n, m, cell, si, neg, ps, E, (g, a, b)))
                for ca, (si, neg, ps) in by_l.items():
                    if si - neg < 0:
                        layer_bad_D.append((n, m, ca, si, neg, E, (g, a, b)))
                    if si - neg - ps > 0:
                        layer_bad_E.append((n, m, ca, si, neg, ps, E, (g, a, b)))
    print('cells total', tot_cells)
    print('cell D<0:', len(bad_D))
    print('cell E>0:', len(bad_E))
    print('layer D<0:', len(layer_bad_D))
    print('layer E>0:', len(layer_bad_E))
    for x in bad_D[:5]:
        print('BADD', x[:5])
    for x in bad_E[:5]:
        print('BADE', x[:6])
    for x in layer_bad_D[:5]:
        print('LBADD', x[:5])
    for x in layer_bad_E[:5]:
        print('LBADE', x[:5])
    json.dump({'cells': tot_cells,
               'cell_D_neg': len(bad_D), 'cell_E_pos': len(bad_E),
               'layer_D_neg': len(layer_bad_D), 'layer_E_pos': len(layer_bad_E),
               'badD': bad_D[:20], 'badE': bad_E[:20],
               'lbadD': layer_bad_D[:20], 'lbadE': layer_bad_E[:20]},
              open(os.path.join(HERE, 'r1522d_layers.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1522d_layers.json')


if __name__ == '__main__':
    main()
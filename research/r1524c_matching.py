# -*- coding: utf-8 -*-
"""R1524-C: (S,I) <-> 负类的「最小总代价双射」结构与代价谱。
代价 = Hamming 距离（两染色中类不同的边数）。用 scipy.optimize.linear_sum_assignment
求完美匹配，统计匹配代价直方图，并抽查匹配对的移动边模式。
"""
import importlib.util, os, random, json, collections
import numpy as np
from scipy.optimize import linear_sum_assignment

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1524c', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

TYPES = ('S', 'T1', 'T2', 'P', 'I')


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


def run(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    if not masks:
        return None
    m = len(E)
    SI, NEG, info = [], [], {}
    for x in masks:
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        e = med.eta(tA, tB)
        info[x] = (tA, tB, cA, cB, e)
        if e > 0:
            SI.append(x)
        elif e < 0:
            NEG.append(x)
    if not SI or not NEG:
        return {'n': n, 'm': m, 'nSI': len(SI), 'nNEG': len(NEG), 'skip': True}
    A = np.array(SI, dtype=np.int64)
    Bv = np.array(NEG, dtype=np.int64)
    # Hamming 距离矩阵
    C = np.zeros((len(A), len(Bv)), dtype=np.int32)
    for i in range(len(A)):
        C[i, :] = np.bitwise_count(A[i] ^ Bv).astype(np.int32)
    ri, ci = linear_sum_assignment(C)
    costs = C[ri, ci]
    return {'n': n, 'm': m, 'nSI': len(SI), 'nNEG': len(NEG),
            'cost_hist': dict(collections.Counter(costs.tolist())),
            'total_cost': int(costs.sum()),
            'pairs_sample': [(int(A[i]), int(Bv[j]), int(C[i, j]),
                              info[SI[i]], info[NEG[j]]) for i, j in list(zip(ri, ci))[:12]],
            'E': E, 'terminals': (g, a, b)}


def main():
    rng = random.Random(556677)
    out = []
    for n in (7, 8):
        for m in (2 * n - 4, 2 * n - 5):
            for t in range(3):
                E = rand_multigraph(n, m, rng)
                g, a, b = rng.sample(range(n), 3)
                r = run(n, E, g, a, b)
                if r is None:
                    continue
                out.append(r)
                if r.get('skip'):
                    print('n=%d m=%d SI=%d NEG=%d SKIP' % (n, m, r['nSI'], r['nNEG']))
                else:
                    print('n=%d m=%d SI=%d NEG=%d cost_hist=%s' %
                          (n, m, r['nSI'], r['nNEG'], r['cost_hist']))
    json.dump(out, open(os.path.join(HERE, 'r1524c_matching.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1524c_matching.json')


if __name__ == '__main__':
    main()
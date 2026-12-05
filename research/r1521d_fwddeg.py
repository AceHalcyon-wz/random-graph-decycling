# -*- coding: utf-8 -*-
"""R1521a 补充统计：m=2n-4 上 (S,I) 的前向度分布 与 商图结构（正确口径）。"""
import importlib.util, os, random, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1521d', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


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
    rng = random.Random(20261023)
    deg_hist = collections.Counter()
    mids_hist = collections.Counter()
    nSI = 0
    inst = 0
    for n in (8, 9, 10):
        m = 2 * n - 4
        for t in range(14):
            E = rand_multigraph(n, m, rng)
            g, a, b = rng.sample(range(n), 3)
            inst += 1
            cols = med.enumerate_colorings(n, E)
            for mask in cols:
                tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
                if (tA, tB) != ('S', 'I'):
                    continue
                nSI += 1
                d = med.DSU(n)
                for i, (u, v) in enumerate(E):
                    if mask >> i & 1:
                        d.union(u, v)
                par = [d.find(v) for v in range(n)]
                cross = [i for i, (u, v) in enumerate(E)
                         if not ((mask >> i) & 1) and par[u] != par[v]]
                deg_hist[len(cross)] += 1
                degc = collections.Counter()
                for i in cross:
                    u, v = E[i]
                    degc[par[u]] += 1
                    degc[par[v]] += 1
                mids = sum(1 for c, dd in degc.items() if dd == 2)
                mids_hist[mids] += 1
    print('instances', inst, 'nSI', nSI)
    print('fwd_degree_hist', dict(sorted(deg_hist.items())))
    print('num_deg2_parts_hist', dict(sorted(mids_hist.items())))
    print('fraction fwd_degree==2: %.4f' % (deg_hist[2] / max(1, nSI)))


if __name__ == '__main__':
    main()
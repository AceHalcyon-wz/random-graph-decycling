# -*- coding: utf-8 -*-
"""r1518e: type-transition matrix of single-edge flips at m=2n-4.
For each valid coloring v, for each legal flip (B->A or A->B), record
(type(v) -> type(w), direction). Aggregate over many instances.
Also record per-type out-degree histograms in each direction.
"""
import importlib.util, json, random
from collections import Counter, defaultdict

SPEC = importlib.util.spec_from_file_location("r1517a", "research/r1517a_median.py")
med = importlib.util.module_from_spec(SPEC); SPEC.loader.exec_module(med)


def build(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    idx = set(masks)
    m = len(E)
    info = {mk: med.kind(mk, n, E, g, a, b) for mk in masks}
    # DSU per coloring
    trans = Counter()
    outdeg = defaultdict(Counter)
    for mk in masks:
        tA, cA, tB, cB = info[mk]
        # build DSUs for A and B
        dA = med.DSU(n); dB = med.DSU(n)
        for i in range(m):
            x, y = E[i]
            if (mk >> i) & 1:
                dA.union(x, y)
            else:
                dB.union(x, y)
        for i in range(m):
            x, y = E[i]
            inA = (mk >> i) & 1
            if not inA:
                if dA.find(x) != dA.find(y):
                    w = mk | (1 << i)
                    if w in idx:
                        tw = info[w]
                        trans[((tA, tB), (tw[0], tw[2]), 'fwd')] += 1
                        outdeg[(tA, tB)]['fwd'] += 1
            else:
                if dB.find(x) != dB.find(y):
                    w = mk & ~(1 << i)
                    if w in idx:
                        tw = info[w]
                        trans[((tA, tB), (tw[0], tw[2]), 'bwd')] += 1
                        outdeg[(tA, tB)]['bwd'] += 1
    return trans, outdeg, info


def main():
    random.seed(12345)
    agg = Counter(); aggdeg = defaultdict(Counter); ninst = 0
    for trial in range(25):
        n = 8; m = 2 * n - 4
        E = []
        while len(E) < m:
            x = random.randrange(n); y = random.randrange(n)
            if x != y:
                E.append((x, y))
        g, a, b = random.sample(range(n), 3)
        trans, outdeg, info = build(n, E, g, a, b)
        agg.update(trans); ninst += 1
        for k in outdeg:
            aggdeg[k].update(outdeg[k])
    print("instances:", ninst)
    types = sorted({str(v) for key in agg for v in key[:2]})
    print("\n== type transition counts (fwd: B->A, level-1; bwd: A->B, level+1) ==")
    for k in sorted(agg, key=lambda z: (str(z[2]), str(z[0]), str(z[1]))):
        print(k, agg[k])
    print("\n== out-degree totals per type ==")
    for t in types:
        d = aggdeg.get(t, Counter())
        print(t, dict(d), "total", sum(d.values()))
    json.dump({str(k): v for k, v in agg.items()}, open("research/r1518e_trans.json", "w"), indent=1)
    print("saved research/r1518e_trans.json")


if __name__ == "__main__":
    main()
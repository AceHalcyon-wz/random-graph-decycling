# -*- coding: utf-8 -*-
"""r1518c: at m=2n-4, check flip-degree structure by type.
Hypothesis (from R1516-C + R1517-A): every (S,I) coloring has exactly 2 legal
B->A flips (both to negative classes); if every negative coloring has exactly 2
legal A->B flips, then bipartite SI<->N graph is 2-regular on both sides and
Delta=0 follows by double counting.
"""
import importlib.util, itertools, json, random, sys
from collections import Counter, defaultdict

SPEC = importlib.util.spec_from_file_location("r1517a", "research/r1517a_median.py")
med = importlib.util.module_from_spec(SPEC); SPEC.loader.exec_module(med)


def degrees(n, E, g, a, b, masks):
    """for each valid coloring mask (1=edge in A), compute type, fwddeg, bwddeg."""
    m = len(E)
    out = []
    # union-find helper for full DSU after adding edge set
    def build_dsu(edge_idx):
        d = med.DSU(n)
        for i in edge_idx:
            x, y = E[i]
            d.union(x, y)
        return d
    for mask in masks:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        # A = edges with bit 1
        Aidx = [i for i in range(m) if (mask >> i) & 1]
        Bidx = [i for i in range(m) if not ((mask >> i) & 1)]
        dA = build_dsu(Aidx)
        dB = build_dsu(Bidx)
        # fwd: move e in B to A: legal iff endpoints in different A-comps
        fwd = 0
        for i in Bidx:
            x, y = E[i]
            if dA.find(x) != dA.find(y):
                fwd += 1
        # bwd: move e in A to B: legal iff endpoints in different B-comps
        bwd = 0
        for i in Aidx:
            x, y = E[i]
            if dB.find(x) != dB.find(y):
                bwd += 1
        out.append((mask, tA, tB, fwd, bwd, cA, cB))
    return out


def analyze(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    rows = degrees(n, E, g, a, b, masks)
    tab = defaultdict(Counter)
    for mask, tA, tB, fwd, bwd, cA, cB in rows:
        tab[(tA, tB)][(fwd, bwd)] += 1
    return rows, tab


def main():
    random.seed(20261023)
    cases = []
    # m = 2n-4 multigraphs: n=8, E size 12
    for trial in range(40):
        n = 8
        m = 2 * n - 4
        E = []
        while len(E) < m:
            x = random.randrange(n); y = random.randrange(n)
            if x == y: continue
            E.append((x, y))
        g, a, b = random.sample(range(n), 3)
        cases.append((n, E, g, a, b))
    stat = Counter()
    deg_examples = defaultdict(list)
    bad = []
    for (n, E, g, a, b) in cases:
        rows, tab = analyze(n, E, g, a, b)
        for (tA, tB), cnt in tab.items():
            for (fwd, bwd), k in cnt.items():
                stat[((tA, tB), 'fwd', fwd)] += k
                stat[((tA, tB), 'bwd', bwd)] += k
                if (tA, tB) == ('S', 'I') and fwd != 2:
                    bad.append(('SI fwd!=2', n, E, (g, a, b), fwd, bwd))
                if tA == 'P' and tB != 'I' or (tA, tB) == ('T1', 'T2'):
                    key = (tA, tB)
                    if bwd != 2:
                        bad.append(('N bwd!=2', key, (g, a, b), fwd, bwd))
    # summarize
    summ = defaultdict(lambda: defaultdict(list))
    for ((tA, tB), kind, d), k in stat.items():
        summ[(tA, tB)][kind].append((d, k))
    print("== flip degree structure at m=2n-4 (40 random multigraphs n=8) ==")
    for key in sorted(summ, key=lambda z: (z[0], z[1])):
        fd = sorted(summ[key].get('fwd', []))
        bd = sorted(summ[key].get('bwd', []))
        print(key, "fwd:", fd, "bwd:", bd)
    print()
    print("bad count:", len(bad))
    for x in bad[:10]:
        print(x)
    json.dump({"bad": bad[:50], "nbad": len(bad)},
              open("research/r1518c_degcheck.json", "w"), indent=1)
    print("saved research/r1518c_degcheck.json")


if __name__ == "__main__":
    main()
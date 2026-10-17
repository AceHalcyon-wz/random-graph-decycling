# -*- coding: utf-8 -*-
"""
R1478 -- capacity redundancy measurement (supply vs demand per context).

Per context: demand = number of cells with eta == -1 (any class);
capacity = sum of eta over cells with eta >= 1; slack = capacity - demand.
Report distribution of slack (min, quantiles), violations (slack < 0),
and the fraction of contexts with slack >= demand (100% redundancy).

Usage: python research/r1478_capacity.py [n] [maxH]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    slacks = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            k = len(H)
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    m10d = {(p, q): v for (p, q, v) in cls.get((1, 0), [])}
                    m01d = {(p, q): v for (p, q, v) in cls.get((0, 1), [])}
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    c00 = [(p, q) for (p, q, v) in cls.get((0, 0), [])]
                    if not c00:
                        continue
                    dem = cap = 0
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        et = (m10d.get((mf2, mg), 0)
                              + m01d.get((mf, mg2), 0)
                              - m11d.get((mf2, mg2), 0))
                        if et == -1:
                            dem += 1
                        elif et >= 1:
                            cap += et
                    if dem == 0 and cap == 0:
                        continue
                    stat["ctx"] += 1
                    sl = cap - dem
                    slacks.append(sl)
                    if sl < 0:
                        stat["viol"] += 1
                    if dem > 0:
                        stat["ctx_with_demand"] += 1
                        if sl >= dem:
                            stat["slack_ge_demand"] += 1
                        if sl == 0:
                            stat["slack_zero"] += 1
    slacks.sort()
    print("== R1478 capacity redundancy (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    if slacks:
        nn_ = len(slacks)
        print("   slack: min=%d  p1=%d  median=%d  max=%d"
              % (slacks[0], slacks[nn_ // 100], slacks[nn_ // 2],
                 slacks[-1]))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)

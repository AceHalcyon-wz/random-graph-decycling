# -*- coding: utf-8 -*-
"""
R1375b -- single-toggle rescue test for negative splits.

For each legit split A (2-coloring of U between f and G) with Z(A) < 0,
check whether there exists j in U such that A xor {j} is legit and
Z(A) + Z(A xor {j}) >= 0.  Also try pairs of toggles (j,k).

Usage: python research/r1375b_togglerescue.py [maxH] [toggles]
"""
import sys
import itertools

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests
from r1371_case1_kernel import build_case1, ftype_of, gtype_of


def main(maxH=5, toggles=1):
    n = 6
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    stats = dict(splits=0, negs=0, rescued=0, unrescued=0)
    worst = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        N_edges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in N_edges]
        for e in cands:
            u, vv = e
            entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
            bynu = {}
            for (nuH, mf, mg, V) in entries:
                bynu.setdefault(nuH, []).append((mf, mg, V))
            for nu, items in bynu.items():
                # per-split data: A = mf (f-side mask); Z = V + Vrev
                Vmap = {}
                for (mf, mg, V) in items:
                    Vmap[(mf, mg)] = V
                fset = set()
                for (mf, mg, V) in items:
                    key = (min(mf, mg), max(mf, mg))
                    if key in fset:
                        continue
                    fset.add(key)
                    Z = V + (Vmap.get((mg, mf), 0))
                    stats["splits"] += 1
                    if Z >= 0:
                        continue
                    stats["negs"] += 1
                    found = False
                    for j in range(m):
                        mf2 = mf ^ (1 << j)
                        mg2 = mg ^ (1 << j)
                        if (mf2, mg2) not in Vmap:
                            continue
                        Z2 = Vmap[(mf2, mg2)] + Vmap.get((mg2, mf2), 0)
                        if Z + Z2 >= 0:
                            found = True
                            break
                    if not found and toggles >= 2:
                        for j1, j2 in itertools.combinations(range(m), 2):
                            mf2 = mf ^ (1 << j1) ^ (1 << j2)
                            mg2 = mg ^ (1 << j1) ^ (1 << j2)
                            if (mf2, mg2) not in Vmap:
                                continue
                            Z2 = Vmap[(mf2, mg2)] + Vmap.get((mg2, mf2), 0)
                            if Z + Z2 >= 0:
                                found = True
                                break
                    if found:
                        stats["rescued"] += 1
                    else:
                        stats["unrescued"] += 1
                        if len(worst) < 6:
                            worst.append((H, e, nu, mf, mg, Z))
    print("stats:", stats)
    for w in worst:
        print("UNRESCUED:", w)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tg = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    main(mh, tg)

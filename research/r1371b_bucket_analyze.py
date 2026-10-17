# -*- coding: utf-8 -*-
"""
R1371b -- analyze failing matching buckets for the case-1 kernel.

Dump: for the first few deficit buckets, the entries (f,F',V) grouped by
union multiset, their masks, V values, and for negatives the reachable
positive pairs via subset moves; identify what blocks the matching.

Usage: python research/r1371b_bucket_analyze.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1341l_second_coeff import Dg_poly
from r1364_pathtransfer import is_forest
from r1368_joint_bmatch import kuhn
from r1371_case1_kernel import build_case1


def main(trials=4, seed=1371):
    rnd = random.Random(seed)
    n = 7
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    ns = [4, 5]
    shown = 0
    for trial in range(trials):
        u, v = sorted(rnd.sample(ns, 2))
        e = (u, v)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
        hidx = list(range(m - 2))
        allsubs = []
        for r in range(1, len(hidx) + 1):
            allsubs.append(list(itertools.combinations(hidx, r)))
        bynu = {}
        for (nuH, mask_f, mask_g, V) in entries:
            bynu.setdefault(nuH, []).append((mask_f, mask_g, V))
        for nu, items in bynu.items():
            demand = [(mf, mg) for (mf, mg, V) in items if V == -1]
            if not demand:
                continue
            pos_set = set((mf, mg) for (mf, mg, V) in items if V > 0)
            unmatched = []
            for (mf, mg) in demand:
                tgts = set()
                for r in range(1, len(hidx) + 1):
                    for S in itertools.combinations(hidx, r):
                        fm2, gm2 = mf, mg
                        for i in S:
                            fm2 &= ~(1 << i)
                            gm2 |= (1 << i)
                        if is_forest(n, edges, fm2) and \
                           is_forest(n, edges, gm2) and (fm2, gm2) in pos_set:
                            tgts.add((fm2, gm2))
                        fm2, gm2 = mf, mg
                        for i in S:
                            fm2 |= (1 << i)
                            gm2 &= ~(1 << i)
                        if is_forest(n, edges, fm2) and \
                           is_forest(n, edges, gm2) and (fm2, gm2) in pos_set:
                            tgts.add((fm2, gm2))
                if not tgts:
                    unmatched.append((mf, mg))
            if unmatched and shown < 4:
                shown += 1
                print("=" * 70)
                print(f"DEFICIT bucket nu={nu} H={H} e={e}")
                print(f"  items: {sorted(set((mf,mg,V) for (mf,mg,V) in items))}")
                for (mf, mg) in unmatched[:6]:
                    # decompose: which edges where
                    fs = [edges[i] for i in hidx if mf >> i & 1]
                    gs = [edges[i] for i in hidx if mg >> i & 1]
                    print(f"  UNMATCHED f={fs} F={gs}")
        # stop after 4 buckets shown
        if shown >= 4:
            break
    print("done")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1371
    main(tr, sd)

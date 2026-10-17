# -*- coding: utf-8 -*-
"""
R1360 -- group statistics of the X_a cancellation (case 2, e = (a,x)).

X_a = T1 - T2' = [d1d2]( a1*A2 - Z*s1 ), verified coefficientwise >= 0
(200/200).  Its pair kernel under star-complementarity is
    K(f, F') = [a1(f)]*[g !~ b](F') - [s1(f)]
with f = a forest of N + e (a !~ x; "contains e") and F' = a forest of N,
star uses complementary to (1,1).
Negative kernel: f in s1 (4-point separated) and g ~ b in F'.
Positive kernel: f in a1 \ s1 (3-point separated, not 4) and g !~ b in F'.

This script buckets the kernel contributions by (f-class, F'-class,
star-channel) and reports net weight per bucket, to locate the cancellation.

Usage: python research/r1360_apair.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom


def main(trials=8, seed=1360):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    tot = {}
    for trial in range(trials):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        star = [(g, y1), (g, y2)]
        edges = H + star
        mH = len(H)
        # weights
        wts = [rnd.randint(1, 3) for _ in range(mH)] + \
              [rnd.randint(1, 3), rnd.randint(1, 3)]
        # enumerate f: forests of N (a !~ x), "containing e"
        Flist = []
        for mask in forests(n, edges):
            find = comps(n, edges, mask)
            if find(a) == find(x):
                continue
            exps = monom(len(edges), mask)
            sb = (exps[-2], exps[-1])
            wF = 1
            for i, w in enumerate(wts):
                if mask >> i & 1:
                    wF *= w
            f3 = (find(g) != find(a)) and (find(g) != find(x))  # 3-sep
            f4 = f3 and (find(g) != find(b)) and \
                (find(a) != find(b)) and (find(x) != find(b))  # 4-sep
            Flist.append((sb, wF, f3, f4))
        # enumerate F': forests of N
        Glist = []
        for mask in forests(n, edges):
            find = comps(n, edges, mask)
            exps = monom(len(edges), mask)
            s = (exps[-2], exps[-1])
            wG = 1
            for i, w in enumerate(wts):
                if mask >> i & 1:
                    wG *= w
            gb = find(g) == find(b)      # g ~ b
            Glist.append((s, wG, gb))
        for (sb, wF, f3, f4) in Flist:
            for (s, wG, gb) in Glist:
                if (sb[0] + s[0], sb[1] + s[1]) != (1, 1):
                    continue
                K = (1 if f3 else 0) * (0 if gb else 1) - (1 if f4 else 0)
                if K == 0:
                    continue
                fc = "s1" if f4 else ("a1ms1" if f3 else "other")
                gc = "gb" if gb else "ngb"
                key = (fc, gc, sb, s)
                tot[key] = tot.get(key, 0) + wF * wG * K
    # aggregate over star-channels
    agg = {}
    for (fc, gc, sb, s), v in tot.items():
        agg[(fc, gc)] = agg.get((fc, gc), 0) + v
    print("== R1360 X_a bucket totals (aggregated fc,gc) ==")
    for k in sorted(agg):
        print("  ", k, agg[k])
    print("== by full channel ==")
    for k in sorted(tot):
        print("  ", k, tot[k])


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1360
    main(tr, sd)

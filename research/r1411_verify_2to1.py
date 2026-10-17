# -*- coding: utf-8 -*-
"""
R1411 -- independent n=10 verification of the "2->1" bucket monotonicity.

For random supports E' (H subset of pairs({0..8}), |H| in [3,6], star
= (9,2),(9,3)), ghost e random non-edge:
  * enumerate ALL cells (f,G) with star-complementary usage (independent
    implementation, from scratch);
  * aggregate V by H-exponent vector nu;
  * for every j with nu_j = 2, require S(nu - e_j) >= S(nu).

Usage: python research/r1411_verify_2to1.py [trials] [seed]
"""
import sys
import random
import itertools
from collections import Counter

# reuse independently-written primitives from R1410 (same file family,
# written from scratch there)
sys.path.insert(0, ".")
from r1410_verify_reduction import forest_masks, type_f, type_g, TAB


def bucket_check(E, e, n, g, a, b, Hset):
    """Return (n_pairs, n_violations) for 2->1 over all buckets."""
    k = len(E)
    fs = sorted(forest_masks(n, E))
    # star edge positions: last two entries of E (convention: E = H + star)
    s1pos = k - 2
    s2pos = k - 1
    bynu = {}
    for mf in fs:
        for mg in fs:
            if ((mf >> s1pos) & 1) + ((mg >> s1pos) & 1) != 1:
                continue
            if ((mf >> s2pos) & 1) + ((mg >> s2pos) & 1) != 1:
                continue
            nu = tuple(((mf >> i) & 1) + ((mg >> i) & 1) for i in range(k - 2))
            ft = type_f(E, mf, n, e[0], e[1], g, a, b)
            gt = type_g(E, mg, n, g, a, b)
            bynu[nu] = bynu.get(nu, 0) + (0 if ft == "ux" else TAB[(ft, gt)])
    pairs = 0
    viol = 0
    for nu, S in bynu.items():
        for j in range(len(nu)):
            if nu[j] == 2:
                nu2 = nu[:j] + (1,) + nu[j + 1:]
                if nu2 in bynu:
                    pairs += 1
                    if bynu[nu2] < S:
                        viol += 1
    return pairs, viol


def main(trials=200, seed=1411):
    n = 10
    g, a, b, y1, y2 = 9, 0, 1, 2, 3
    star = [(g, y1), (g, y2)]
    rnd = random.Random(seed)
    allpairs = list(itertools.combinations(range(9), 2))
    stat = Counter()
    for t in range(trials):
        mh = rnd.randint(3, 6)
        H = rnd.sample(allpairs, mh)
        E = list(H) + list(star)
        cand = [p for p in itertools.combinations(range(n), 2)
                if p not in set(H) | set(star)]
        e = rnd.choice(cand)
        pr, vi = bucket_check(E, e, n, g, a, b, set(H))
        stat["supports"] += 1
        stat["pairs"] += pr
        stat["violations"] += vi
        if vi:
            stat["bad_supports"] += 1
            print("VIOLATION:", H, e, vi)
    print("== R1411 independent n=10 2->1 bucket verification ==")
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1411
    main(tr, sd)

# -*- coding: utf-8 -*-
"""
R1407d -- bucket-vs-fullsplit comparison.

For every config (H, e):
  * buckets: nu (H-edge exponent vector in {0,1,2}^{H}); bucket sum S(nu) =
    sum of V over all complementary-star cells with that nu  (this is exactly
    the coefficient of B_11 at monomial w^nu).
  * S_full := S(1)  = the all-ones bucket = full-split family over W.
Compare S(nu) with S_full for every nu:
  counts of <, =, >; the extrema; and negatives (should be none).
This decides the direction of the R1380 reduction:
  if S(nu) >= S_full for all nu, then S_full >= 0 implies all buckets >= 0.

Usage: python research/r1407d_buckets.py [maxH] [n]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import build_case1


def main(maxH=3, n=6):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    conf_tot = 0
    less = equal = greater = 0
    min_diff = 10 ** 9
    max_diff = -10 ** 9
    neg_buckets = []
    bucket_tot = 0
    # monotonicity probes for single-edge moves
    e01_up = e01_dn = 0     # 0 -> 1 : S(nu+delta) - S(nu) : count of increase/decrease
    e21_up = e21_dn = 0     # 2 -> 1
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            u, vv = e
            entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
            bynu = {}
            for (nuH, mf, mg, V) in entries:
                bynu.setdefault(nuH, 0)
                bynu[nuH] += V
            if not bynu:
                continue
            conf_tot += 1
            k = len(H)
            full_key = tuple([1] * k)
            if full_key not in bynu:
                continue
            Sfull = bynu[full_key]
            for nu, S in bynu.items():
                bucket_tot += 1
                if S < 0:
                    neg_buckets.append((maskH, tuple(e), nu, S))
                d = S - Sfull
                if d < 0:
                    less += 1
                    if d < min_diff:
                        min_diff = d
                elif d == 0:
                    equal += 1
                else:
                    greater += 1
                    if d > max_diff:
                        max_diff = d
            # single-edge monotonicity probes
            for nu, S in bynu.items():
                for j in range(k):
                    if nu[j] == 0:
                        nu2 = list(nu)
                        nu2[j] = 1
                        S2 = bynu.get(tuple(nu2))
                        if S2 is not None:
                            if S2 > S:
                                e01_up += 1
                            elif S2 < S:
                                e01_dn += 1
                    if nu[j] == 2:
                        nu2 = list(nu)
                        nu2[j] = 1
                        S2 = bynu.get(tuple(nu2))
                        if S2 is not None:
                            if S2 > S:
                                e21_up += 1
                            elif S2 < S:
                                e21_dn += 1
    print("== bucket vs full-split comparison ==")
    print("  configs =", conf_tot, " buckets =", bucket_tot)
    print("  S(nu) < Sfull :", less, " (min diff", min_diff, ")")
    print("  S(nu) = Sfull :", equal)
    print("  S(nu) > Sfull :", greater, " (max diff", max_diff, ")")
    print("  negative buckets =", len(neg_buckets))
    for row in neg_buckets[:10]:
        print("   NEG bucket:", row)
    print("== single-edge monotonicity (bucket sums) ==")
    print("  0->1 : up", e01_up, " down", e01_dn)
    print("  2->1 : up", e21_up, " down", e21_dn)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    main(mh, nn)

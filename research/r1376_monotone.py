# -*- coding: utf-8 -*-
"""
R1376 -- monotonicity of bucket sums under profile moves (renormalization
test).

Within a fixed (N, e): for every profile (B,U) (B=occ-2 edges, U=occ-1
edges) and every j:
  (i)  S(B,U) <= S(B+j, U-j) ?   [j moves U -> B]
  (ii) S(B,U) <= S(B, U-j) ?     [j moves U -> 0]
  (iii) S(B+j, U) vs S(B, U-j) ?
Also: S(empty) = 0 baseline.

Bucket sums computed via bucket-sum = Sum over legit splits A of [V(A)+V(A^c)]
(the same as sum of V over ordered pairs).

Usage: python research/r1376_monotone.py [maxH]
"""
import sys
import itertools

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import build_case1


def bucket_sums(entries, m):
    bynu = {}
    for (nuH, mf, mg, V) in entries:
        bynu.setdefault(nuH, []).append((mf, mg, V))
    out = {}
    for nu, items in bynu.items():
        out[nu] = sum(V for (_, _, V) in items)
    return out


def main(maxH=5):
    n = 6
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    stats = dict(i_bad=0, ii_bad=0, iii_bad=0, checks_i=0, checks_ii=0,
                 checks_iii=0, min_sum=10 ** 9)
    ex = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        N_edges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in N_edges]
        for e in cands:
            entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
            S = bucket_sums(entries, m)
            mH = len(H)
            base = S.get((0,) * mH)
            if base is not None:
                stats["min_base"] = min(stats.get("min_base", 10 ** 9),
                                        base)
                if base < 0:
                    stats["base_neg"] = stats.get("base_neg", 0) + 1
            # profile key: tuple (o_e for H-edges e): 0,1,2
            for nu, val in S.items():
                stats["min_sum"] = min(stats["min_sum"], val)
                for j in range(mH):
                    if nu[j] == 1:
                        nuB = list(nu)
                        nuB[j] = 2
                        nu0 = list(nu)
                        nu0[j] = 0
                        # (i) U -> B
                        stats["checks_i"] += 1
                        if tuple(nuB) in S:
                            if val > S[tuple(nuB)]:
                                stats["i_bad"] += 1
                                if len(ex) < 6:
                                    ex.append(("i", H, e, nu, j, val,
                                               S[tuple(nuB)]))
                        # (ii) U -> 0
                        stats["checks_ii"] += 1
                        if tuple(nu0) in S:
                            if val > S[tuple(nu0)]:
                                stats["ii_bad"] += 1
                                if len(ex) < 6:
                                    ex.append(("ii", H, e, nu, j, val,
                                               S[tuple(nu0)]))
                        # (iii)
                        if tuple(nuB) in S and tuple(nu0) in S:
                            stats["checks_iii"] += 1
                            if S[tuple(nu0)] > S[tuple(nuB)]:
                                stats["iii_bad"] += 1
    print("stats:", stats)
    for t in ex:
        print("VIOLATION:", t)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    main(mh)

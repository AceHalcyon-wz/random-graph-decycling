# -*- coding: utf-8 -*-
"""
R1375 -- per-split nonnegativity test.

Within a bucket: f = B u A, G = B u (U \\ A)  (B=occupancy-2 shared edges,
U=occupancy-1 split edges; A subset of U).  swap = A -> U\\A.

Define Z(split) = 1[iota(f)] T(phi_f, gamma_G) + 1[iota(G)] T(phi_G, gamma_f)
where T is the symmetric kernel table, phi=merge-type, gamma=plain type.

Test: Z >= 0 for every split (exhaustive n=6 |H|<=5 + random n=7).

Usage: python research/r1375_splitpos.py [maxH]
"""
import sys
import itertools

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import build_case1, ftype_of, gtype_of

TAB = {
    ("gab", "gab"): 0, ("gab", "ga"): 0, ("gab", "gb"): 0,
    ("gab", "ab"): 0, ("gab", "sep"): -1,
    ("ga", "gab"): 0, ("ga", "ga"): 0, ("ga", "gb"): 1,
    ("ga", "ab"): 1, ("ga", "sep"): 0,
    ("gb", "gab"): 0, ("gb", "ga"): 1, ("gb", "gb"): 0,
    ("gb", "ab"): 1, ("gb", "sep"): 0,
    ("ab", "gab"): 0, ("ab", "ga"): 1, ("ab", "gb"): 1,
    ("ab", "ab"): 2, ("ab", "sep"): 1,
    ("sep", "gab"): -1, ("sep", "ga"): 0, ("sep", "gb"): 0,
    ("sep", "ab"): 1, ("sep", "sep"): 0,
}


def main(maxH=5):
    n = 6
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    stats = dict(splits=0, Zneg=0, Zvals={}, buckets=0, bucketneg=0)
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
                stats["buckets"] += 1
                # group splits: A <-> U\A identified by unordered pair
                seen = set()
                bsum_bad = False
                for (mf, mg, V) in items:
                    key = (min(mf, mg), max(mf, mg))
                    if key in seen:
                        continue
                    seen.add(key)
                    # ordered pair (mf, mg): Z = V(mf,mg) + V(mg,mf)
                    # V(mg,mf): find it
                    Vrev = None
                    for (mf2, mg2, V2) in items:
                        if mf2 == mg and mg2 == mf:
                            Vrev = V2
                            break
                    if Vrev is None:
                        Vrev = 0
                    Z = V + Vrev
                    stats["splits"] += 1
                    stats["Zvals"][Z] = stats["Zvals"].get(Z, 0) + 1
                    if Z < 0:
                        stats["Zneg"] += 1
                        bsum_bad = True
                        if len(worst) < 5:
                            worst.append((H, e, nu, mf, mg, Z))
                if bsum_bad:
                    stats["bucketneg"] += 1
    print("stats:", stats)
    for w in worst:
        print("Z<0 example:", w)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    main(mh)

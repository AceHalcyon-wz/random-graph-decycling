# -*- coding: utf-8 -*-
"""
R1363 (v2) -- star-exchange involution on negative entries of X_a.

For a pair (f, F') with star uses complementary to (1,1) (each star edge
sits on exactly one side), exchange the star edges between the two sides:
    xor = (mask_f ^ mask_g) & starmask
    f*  = mask_f ^ xor,   F'* = mask_g ^ xor
This keeps the monomial nu EXACTLY (each star edge keeps total multiplicity
1; non-star edges untouched) and is an involution.

It is a negative entry iff K(f,F') = [a1][A2] - [s1] = -1, i.e.
    f in s1 (4-point separated) and g ~ b in F'.
The paired kernel needs [A2(F'*)] and [a1(F*)] etc.

We measure the pairing outcome:
  plus1  : K(f*,F'*) = +1   (perfect cancellation)
  zero   : K = 0
  bad    : F* or F'* not a forest, or K = -1 (should not happen)

Usage: python research/r1363_swapexchange.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom


def is_forest(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru == rv:
                return False
            par[ru] = rv
    return True


def main(trials=6, seed=1363):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    tot = {"neg": 0, "plus1": 0, "zero": 0, "badforest": 0,
           "badminus1": 0}
    fails = []
    for trial in range(trials):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        star = [(g, y1), (g, y2)]
        edges = H + star
        m = len(edges)
        starmask = (1 << (m - 2)) | (1 << (m - 1))
        Fmul = []
        for mask_f in forests(n, edges):
            ff = comps(n, edges, mask_f)
            if ff(a) == ff(x):
                continue
            fa3 = (ff(g) != ff(a)) and (ff(g) != ff(x))
            fa4 = fa3 and (ff(g) != ff(b)) and \
                (ff(a) != ff(b)) and (ff(x) != ff(b))
            Fmul.append((mask_f, fa3, fa4))
        Gmul = []
        for mask_g in forests(n, edges):
            fg = comps(n, edges, mask_g)
            gb = fg(g) == fg(b)
            Gmul.append((mask_g, gb))
        for (mask_f, fa3, fa4) in Fmul:
            if not fa4:
                continue
            for (mask_g, gb) in Gmul:
                if not gb:
                    continue
                if (mask_f >> (m - 2) & 1) + (mask_g >> (m - 2) & 1) != 1:
                    continue
                if (mask_f >> (m - 1) & 1) + (mask_g >> (m - 1) & 1) != 1:
                    continue
                tot["neg"] += 1
                xor = (mask_f ^ mask_g) & starmask
                f2, g2 = mask_f ^ xor, mask_g ^ xor
                if not is_forest(n, edges, f2) or not is_forest(n, edges, g2):
                    tot["badforest"] += 1
                    if len(fails) < 5:
                        fails.append(("forest", H, x, bin(mask_f),
                                      bin(mask_g)))
                    continue
                ff2 = comps(n, edges, f2)
                fg2 = comps(n, edges, g2)
                # f* class (on F* = f* + e): a1 needs g !~ a and g !~ x
                fa3n = (ff2(g) != ff2(a)) and (ff2(g) != ff2(x))
                fa4n = fa3n and (ff2(g) != ff2(b)) and \
                    (ff2(a) != ff2(b)) and (ff2(x) != ff2(b))
                A2n = None
                # A2(F'*) = g !~ b in F'*
                gbn = fg2(g) == fg2(b)
                A2n = 0 if gbn else 1
                K = (1 if fa3n else 0) * A2n - (1 if fa4n else 0)
                if K == 1:
                    tot["plus1"] += 1
                elif K == 0:
                    tot["zero"] += 1
                else:
                    tot["badminus1"] += 1
                    if len(fails) < 8:
                        fails.append(("K=-1", H, x, bin(mask_f),
                                      bin(mask_g)))
    print("== R1363v2 star-exchange involution ==", tot)
    for t in fails:
        print("FAIL:", t)


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1363
    main(tr, sd)

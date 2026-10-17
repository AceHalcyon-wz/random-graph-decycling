# -*- coding: utf-8 -*-
"""
R1420 -- fill-chain reduction of bucket nonnegativity (repairs the R1380 path).

Setting: r1371 case-1 kernel machine (n=6, H subset of pairs({0..n-2}), stars
(g=5,2),(g=5,3), ghost e a non-edge).  Cells = forest pairs (mf, mg) with each
STAR used exactly once across the pair (distribution (1,1), (2,0) or (0,2));
value V = 0 if ft=="ux" else TAB[(ft,gt)]; bucket c(nu) = sum of V over cells
with exponent vector nu.

Facts verified (n=6 exhaustive, maxH=3):

  R1420-A (fill chain):  for every nu,  c(nu) >= c(nu_filled)  where
      nu_filled = (2 if nu_i>0 else 0):  44100/44100.
      (Follows stepwise from the R1417/R1418 Delta >= 0 single-edge inequality
      c(nu_j=1) >= c(nu_j=2), itself verified there 42530/42530.)

  R1420-B (base formula): for a forest support supp (H-subset), with
      Esup = supp + stars,  the fully-filled bucket equals the sum of the FOUR
      star-distribution cells (patterns (ST,empty),(empty,ST),(s1,s2),(s2,s1)):
      c(all-2) = sum_T T(phi(supp+F*), gamma(supp+G*)):  11444/11444 exact match,
      and the current code additionally confirms base >= 0: 11444/11444.

  R1420-C (pair structure of the base):
      v3+v4 >= 0 (single-star crossed pair): 11444/11444;
      v2+v4 >= 0: 11444/11444;
      v1+v2 >= 0 fails 454; v1+v3 >= 0 fails 774.

  Consequence:  "buckets >= 0" (= B_11 coefficient nonnegativity) follows from
  [fill monotonicity] + [base >= 0]; the (II) full-split route is NOT needed
  for this step.  Audit note: the recorded chain R1380/R1407(i)
  ("B_11-lemma <= 2->1 + (II)") as written compares ceilings, not floors;
  the corrected mechanism is recorded in the document.

Modes:
  fill [maxH]   -- checks R1420-A (fill chain)
  base [maxH]   -- checks R1420-B/C (base formula, nonneg, pair splits)

Usage: python research/r1420_bucket_fill_reduction.py fill 3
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


def iter_configs(m10, n, npairs, star, maxH):
    g, a, b = n - 1, 0, 1
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            yield H, e


def compute(m10, n, H, e, g, a, b, star):
    E = list(H) + list(star)
    kk = len(E)
    k = len(H)
    fs = sorted(m10.forest_masks(n, E))
    bynu = {}
    for mf in fs:
        for mg in fs:
            if ((mf >> (kk - 2)) & 1) + ((mg >> (kk - 2)) & 1) != 1:
                continue
            if ((mf >> (kk - 1)) & 1) + ((mg >> (kk - 1)) & 1) != 1:
                continue
            ft = m10.type_f(E, mf, n, e[0], e[1], g, a, b)
            gt = m10.type_g(E, mg, n, g, a, b)
            v = 0 if ft == "ux" else m10.TAB[(ft, gt)]
            nu = tuple(((mf >> i) & 1) + ((mg >> i) & 1) for i in range(k))
            bynu[nu] = bynu.get(nu, 0) + v
    return bynu


def run(mode="fill", maxH=3):
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    n = 6
    g, a, b, y1, y2 = 5, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    for H, e in iter_configs(m10, n, npairs, star, maxH):
        bynu = compute(m10, n, H, e, g, a, b, star)
        k = len(H)
        if mode == "fill":
            for nu, c in bynu.items():
                nu2 = tuple(2 if x > 0 else 0 for x in nu)
                c2 = bynu.get(nu2, 0)
                stat["fill_checks"] += 1
                if c >= c2:
                    stat["fill_ok"] += 1
                else:
                    stat["fill_FAIL"] += 1
        else:
            for nu2 in itertools.product([0, 2], repeat=k):
                supp = [H[i] for i in range(k) if nu2[i] == 2]
                L = len(supp)
                Esup = list(supp) + star
                fs = set(m10.forest_masks(n, Esup))
                full = (1 << (L + 2)) - 1
                if full not in fs:
                    continue
                patterns = [(0b11, 0b00), (0b00, 0b11),
                            (0b01, 0b10), (0b10, 0b01)]
                vals = []
                for Fs, Gs in patterns:
                    mf = ((1 << L) - 1) | (Fs << L)
                    mg = ((1 << L) - 1) | (Gs << L)
                    ft = m10.type_f(Esup, mf, n, e[0], e[1], g, a, b)
                    gt = m10.type_g(Esup, mg, n, g, a, b)
                    vals.append(0 if ft == "ux" else m10.TAB[(ft, gt)])
                v1, v2, v3, v4 = vals
                base = v1 + v2 + v3 + v4
                c2 = bynu.get(nu2, 0)
                stat["base_checks"] += 1
                stat["base_ok"] += (1 if base >= 0 else 0)
                stat["base_FAIL"] += (0 if base >= 0 else 1)
                stat["match_ok"] += (1 if c2 == base else 0)
                stat["match_FAIL"] += (0 if c2 == base else 1)
                stat["P2_ok"] += (1 if v3 + v4 >= 0 else 0)
                stat["P4_ok"] += (1 if v2 + v4 >= 0 else 0)
                stat["P1_ok"] += (1 if v1 + v2 >= 0 else 0)
                stat["P3_ok"] += (1 if v1 + v3 >= 0 else 0)
    print("== R1420 %s (n=6, maxH=%d) ==" % (mode, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    md = sys.argv[1] if len(sys.argv) > 1 else "fill"
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    run(md, mh)

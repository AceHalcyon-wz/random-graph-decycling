# -*- coding: utf-8 -*-
"""
R1422 -- finite fingerprints of the 4-cell base lemma (bucket nonnegativity chain).

base = v1+v2+v3+v4 over the four star-distribution patterns
  (ST,0),(0,ST),(s1,s2),(s2,s1)  with
  vi = 0 if phi==ux else TAB[(phi_i, gamma_i)].

Verified fingerprints (n=6 maxH=3: 11444 base checks; n=7 maxH=3: 64637):
  * base >= 0:  all checks pass.
  * (L1): v3 < 0  ==>  (phi1,gamma2) = ('gab','sep')  AND
          (phi2,gamma1) in {('ab','ga'),('ab','gb'),('gb','ga'),('ga','gb')}
          (all TAB = +1);  hence v3+v4 = 0.  Mirror statement for v4<0.
          The ('ab',*) patterns occur when e misses {g,a,b};
          the ('gb','ga')/('ga','gb') patterns are the e-touches-{g,a,b} family.
  * (L2): v1+v2 < 0  ==>  (v1+v2, v3+v4) in {(-1,+1), (-2,+2)} exactly
          (n=6: 186+186+82 cases; n=7: 1412+454 cases; no other combination).

Usage: python research/r1422_base_fingerprints.py [n] [maxH]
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
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    fp = Counter()
    fpL1 = Counter()
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            k = len(H)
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
                typs = []
                for Fs, Gs in patterns:
                    mf = ((1 << L) - 1) | (Fs << L)
                    mg = ((1 << L) - 1) | (Gs << L)
                    ft = m10.type_f(Esup, mf, n, e[0], e[1], g, a, b)
                    gt = m10.type_g(Esup, mg, n, g, a, b)
                    vals.append(0 if ft == "ux" else m10.TAB[(ft, gt)])
                    typs.append((ft, gt))
                v1, v2, v3, v4 = vals
                stat["base_checks"] += 1
                stat["base_ok"] += 1 if v1 + v2 + v3 + v4 >= 0 else 0
                stat["base_FAIL"] += 0 if v1 + v2 + v3 + v4 >= 0 else 1
                ok3 = {("ab", "ga"), ("ab", "gb"),
                       ("gb", "ga"), ("ga", "gb")}
                ok4 = {("ab", "ga"), ("ab", "gb"),
                       ("gb", "ga"), ("ga", "gb")}
                if v3 < 0:
                    fpL1[(typs[2], typs[3])] += 1
                    if typs[2] == ("gab", "sep") and typs[3] in ok3:
                        stat["L1_v3_ok"] += 1
                    else:
                        stat["L1_v3_ANOMALY"] += 1
                if v4 < 0:
                    if typs[3] == ("gab", "sep") and typs[2] in ok4:
                        stat["L1_v4_ok"] += 1
                    else:
                        stat["L1_v4_ANOMALY"] += 1
                if v1 + v2 < 0:
                    fp[(v1 + v2, v3 + v4)] += 1
    print("== R1422 base fingerprints (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   L2 (v1+v2<0) complement table:", dict(fp))
    print("   L1 (v3<0) type pairs:", dict(fpL1))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)

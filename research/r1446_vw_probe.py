# -*- coding: utf-8 -*-
"""
R1446 -- probe: exact relation between machine V (= build_case1 value) and
the W-formula W(tf,tg) = -(p_f-p_g)(q_f-q_g)+r_f+r_g.

Candidates:
  V == W                          (plain)
  V == W + S*(1-ux)               (S = [tg=='sep'], ux = [tf=='ux'])
  V == Wp := (0 if tf=='ux' else W)
Check all three over every cell of every class (c00/c10/c01/c11) for small n.

Usage: python research/r1446_vw_probe.py [n] [maxH]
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


P_OF = {"gab": 0, "ga": 0, "gb": 1, "ab": 1, "sep": 1}
Q_OF = {"gab": 0, "ga": 1, "gb": 0, "ab": 1, "sep": 1}
R_OF = {"gab": 0, "ga": 0, "gb": 0, "ab": 1, "sep": 0}


def W(f, g):
    return -(P_OF[f] - P_OF[g]) * (Q_OF[f] - Q_OF[g]) + R_OF[f] + R_OF[g]


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    conv = Counter()
    ex = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            for (nuH, mf, mg, V) in entries:
                tf = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                tg = m10.type_g(edges, mg, n, g, a, b)
                S = 1 if tg == "sep" else 0
                ux = 1 if tf == "ux" else 0
                if ux:
                    w = 0
                else:
                    w = W(tf, tg)
                tests = (V == w,
                         V == w + S * (1 - ux),
                         V == (0 if ux else W(tf, tg)))
                stat["cells"] += 1
                for tname, ok in zip(("plain", "plusS", "wp"), tests):
                    if ok:
                        stat[tname] += 1
                conv[(tf, tg)] += 1
                # record discrepancies for the first few
                if not tests[1] and len(ex) < 10:
                    ex.append((n, H, e, (mf, mg), tf, tg, V, w, S, ux))
    print("== R1446 V-vs-W probe (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   (tf,tg) census:")
    for kk, c in conv.most_common(40):
        print("     %-16s %d" % (str(kk), c))
    for r in ex:
        print("   EX", r)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)

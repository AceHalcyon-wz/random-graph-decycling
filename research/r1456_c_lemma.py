# -*- coding: utf-8 -*-
"""
R1456 -- c-lemma independent verifier.

LEMMA (c-nonnegativity; candidate PROVED by 4-case paper analysis):
For every double-extendable, non-ux cell of the fill-step context,
  c := pX'*qY + pY*qX' - dpF*dqG - dqF*dpG + rX' + rY >= 0,
where p/q/r are the usual type scalars and dpF = pX'-pX etc.

This script re-checks c >= 0 over large contexts, with a DELIBERATELY
independent code path (no import of r1442/r1449; own type computation via
r1410 only for tf/tg; scalars built from an explicit table).

Usage: python research/r1456_c_lemma.py [n] [maxH]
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


# explicit scalar table: type -> (p, q, r)
SC = {"gab": (0, 0, 0), "ga": (0, 1, 0), "gb": (1, 0, 0),
      "ab": (1, 1, 1), "sep": (1, 1, 0)}


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    examples = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            k = len(H)
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    m10d = {(p, q): v for (p, q, v) in cls.get((1, 0), [])}
                    m01d = {(p, q): v for (p, q, v) in cls.get((0, 1), [])}
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    c00 = [(p, q) for (p, q, v) in cls.get((0, 0), [])]
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        if not ((mf2, mg) in m10d and (mf, mg2) in m01d
                                and (mf2, mg2) in m11d):
                            continue
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        if X == "ux" or Xp == "ux":
                            continue
                        (pXp, qXp, rXp) = SC[Xp]
                        (pX, qX, rX) = SC[X]
                        (pY, qY, rY) = SC[Y]
                        (pYp, qYp, rYp) = SC[Yp]
                        dpF, dqF = pXp - pX, qXp - qX
                        dpG, dqG = pY - pYp, qY - qYp
                        c = (pXp * qY + pY * qXp
                             - dpF * dqG - dqF * dpG + rXp + rY)
                        stat["cells"] += 1
                        if c < 0:
                            stat["c_neg"] += 1
                            if len(examples) < 5:
                                examples.append((Xp, X, Y, Yp, c))
                        elif c == 0:
                            stat["c_zero"] += 1
                        else:
                            stat["c_pos"] += 1
    print("== R1456 c-lemma verifier (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    for r in examples:
        print("   NEG", r)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)

# -*- coding: utf-8 -*-
"""
R1454 -- structured pairing search: negative cells vs combinations of
positive cells sharing a ROW (same f-transition) or a COLUMN (same
G-transition).  Tests per-context domination:
  sum of positive counts >= negative count  (in every context where neg>0)
for 2- and 3-cell families, restricted to same-row / same-column members.

Usage: python research/r1454_pairing2.py [n] [maxH]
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


def eta_val(Xp, X, Y, Yp):
    return (-(P_OF[Xp] - P_OF[Y]) * (Q_OF[Xp] - Q_OF[Y])
            - (P_OF[Xp] - P_OF[X]) * (Q_OF[Y] - Q_OF[Yp])
            - (Q_OF[Xp] - Q_OF[X]) * (P_OF[Y] - P_OF[Yp])
            + R_OF[Y] + R_OF[Xp])


NEG = [
    ("sep", "sep", "gab", "gab"), ("sep", "ab", "gab", "gab"),
    ("sep", "ga", "gab", "gab"), ("sep", "gb", "gab", "gab"),
    ("gab", "gab", "sep", "sep"), ("gab", "gab", "sep", "ab"),
    ("gab", "gab", "sep", "ga"), ("gab", "gab", "sep", "gb"),
    ("sep", "ga", "sep", "gb"), ("sep", "gb", "sep", "ga"),
    ("sep", "ga", "ga", "gab"), ("sep", "gb", "gb", "gab"),
    ("ga", "gab", "sep", "ga"), ("gb", "gab", "sep", "gb"),
]


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    ctxlist = []
    poscells = set()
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
                    cnt = Counter()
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
                        cnt[(Xp, X, Y, Yp)] += 1
                    if cnt:
                        ctxlist.append(cnt)
                        for kk in cnt:
                            if eta_val(*kk) >= 1:
                                poscells.add(kk)
    print("== R1454 structured pairing (n=%d, maxH=%d; %d ctx) =="
          % (n, maxH, len(ctxlist)))
    poslist = sorted(poscells)
    found = {}
    for nk in NEG:
        rowm = [pk for pk in poslist if (pk[0], pk[1]) == (nk[0], nk[1])]
        colm = [pk for pk in poslist if (pk[2], pk[3]) == (nk[2], nk[3])]
        cands = list(set(rowm) | set(colm))
        best = None
        # pairs and triples (allow multiplicity 2 of a single cell)
        fams = []
        for x in cands:
            fams.append((x, x))
        for x, y in itertools.combinations(cands, 2):
            fams.append((x, y))
        for x, y, z in itertools.combinations(cands, 3):
            fams.append((x, y, z))
        for fam in fams:
            ok = True
            seen = False
            for cnt in ctxlist:
                vn = cnt.get(nk, 0)
                if vn == 0:
                    continue
                seen = True
                if sum(cnt.get(f_, 0) for f_ in fam) < vn:
                    ok = False
                    break
            if ok and seen:
                best = fam
                break
        found[nk] = best
        print("   NEG %-28s <- %s" % (str(nk), best))
    mn = sum(1 for k in found if found[k] is None)
    print("   unresolved negative cells: %d / %d" % (mn, len(NEG)))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)

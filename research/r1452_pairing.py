# -*- coding: utf-8 -*-
"""
R1452 -- pairing search for the 14 negative transition cells.

Negative cells (eta=-1):
  F-type (4): (sep->x) x (gab,gab)         x in {sep,ab,ga,gb}
  B-type (4): (gab,gab) x (sep->x)         x in {sep,ab,ga,gb}
  C-type (6): (sep->ga)x(sep->gb), (sep->gb)x(sep->ga),
              (sep->ga)x(ga->gab), (sep->gb)x(gb->gab),
              (ga->gab)x(sep->ga), (gb->gab)x(sep->gb)

Search: for each negative cell, find positive cells (eta>=1) whose per-context
count dominates it, individually; then greedy set cover for domination of all
negative mass by a small family of positive cells.  Report the best families.

Usage: python research/r1452_pairing.py [n] [maxH]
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
    # per-context count matrices
    ctxlist = []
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
    print("== R1452 pairing search (n=%d, maxH=%d); %d contexts =="
          % (n, maxH, len(ctxlist)))
    # per-context: negative mass vs whole positive mass
    totneg = totpos = 0
    violN = 0
    for cnt in ctxlist:
        nm = sum(v for k, v in cnt.items() if k in
                 [tuple(x) for x in NEG])
        pm = sum(eta_val(*k) * v for k, v in cnt.items()
                 if eta_val(*k) >= 1)
        totneg += nm
        totpos += pm
    print("   total negative-cell count (14 cells):", totneg)
    print("   total positive mass (eta-weighted):", totpos)
    # domination search: for each neg cell, find single positive cells with
    # cnt_pos >= cnt_neg in EVERY context containing the neg cell
    cand_pos = Counter()
    for cnt in ctxlist:
        for k, v in cnt.items():
            if eta_val(*k) >= 1:
                cand_pos[k] += v
    print("   positive cells seen:", len(cand_pos))
    for nk in NEG:
        best = []
        for pk, _ in cand_pos.most_common():
            ok = True
            seen = False
            for cnt in ctxlist:
                vn = cnt.get(nk, 0)
                if vn == 0:
                    continue
                seen = True
                if cnt.get(pk, 0) < vn:
                    ok = False
                    break
            if ok and seen:
                best.append(pk)
        print("   NEG %s dominated by: %s" % (nk, best[:6]))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)

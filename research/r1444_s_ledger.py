# -*- coding: utf-8 -*-
"""
R1444 -- sub-ledger of L1 (the double-extendable ledger) of the fill step.

L1 = S1 + S2 - S3 where
  S1 = sum over ef&eg cells of W(X, Y)    (A10 restricted to double-ext)
  S2 = sum over ef&eg cells of W(X', Y')  (A01 restricted to double-ext)
  S3 = sum over ef&eg cells of W(X, Y')   (== A11)
Also global sub-ledgers:
  T1 = sum over ef cells W(X,Y)   (== A10)
  T2 = sum over eg cells W(X',Y') (== A01)
  T3 = S3 (== A11)
Report per-context sign violation counts of S1..S3, plus the joint stats of
(Delta, L1, L2, L3) and the identity checks delta == T1+T2-T3.

Also report the '<=' style comparisons: how often S1>=0, S2>=0, S3>=0.

Usage: python research/r1444_s_ledger.py [n] [maxH]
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
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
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
                    if not c00:
                        continue
                    S = [0, 0, 0]
                    T = [0, 0, 0]
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        if ef:
                            T[0] += m10d[(mf2, mg)]
                            if eg:
                                S[0] += m10d[(mf2, mg)]
                            else:
                                S[1] += m10d[(mf2, mg)]
                        if eg:
                            T[1] += m01d[(mf, mg2)]
                            if ef:
                                S[0] += m01d[(mf, mg2)]
                            else:
                                S[2] += m01d[(mf, mg2)]
                        if efg:
                            T[2] += m11d[(mf2, mg2)]
                            S[0] -= m11d[(mf2, mg2)]
                        # S1/S2/S3 restricted pieces computed below
                    # recompute S1,S2,S3 explicitly for clarity
                    s1 = s2 = s3 = 0
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        if (mf2, mg) in m10d and (mf, mg2) in m01d \
                                and (mf2, mg2) in m11d:
                            s1 += m10d[(mf2, mg)]
                            s2 += m01d[(mf, mg2)]
                            s3 += m11d[(mf2, mg2)]
                    stat["ctx"] += 1
                    for name_, val in (("S1", s1), ("S2", s2), ("S3", s3),
                                       ("L1", S[0]), ("L2", S[1]),
                                       ("L3", S[2]),
                                       ("T1", T[0]), ("T2", T[1]),
                                       ("T3", T[2])):
                        if val < 0:
                            stat[name_ + "_neg"] += 1
                        if val > 0:
                            stat[name_ + "_pos"] += 1
                    if T[0] + T[1] - T[2] != S[0] + S[1] + S[2]:
                        stat["identity_fail"] += 1
                    if T[0] + T[1] - T[2] < 0:
                        stat["Delta_neg"] += 1
                    if s1 + s2 - s3 != S[0]:
                        stat["L1_fail"] += 1
    print("== R1444 sub-ledger (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)

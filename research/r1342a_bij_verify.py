# -*- coding: utf-8 -*-
"""
R1342-A verification -- the K-3 contraction bijection, checked directly.

domain    = { F forest of N : g-y1 in F }
codomain  = { F' forest of H^[y1] }
phi(F)    = (F minus g-y1) with vertex g contracted onto y1
            (edge g-y' -> edge y1-y';  parallel edges kept as distinct objects)

Checks per configuration (exhaustive over forests, exact):
  B1: phi(F) is a forest of H^[y1]  (well-definedness)
  B2: phi is injective on the domain
  B3: phi is surjective onto the codomain
  B4: class of phi(F) on {y1,a,b} == class of F on {g,a,b}   (relabelled)

Usage: python research/r1342a_bij_verify.py exh 5
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")


def is_forest(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru == rv:
                return False
            par[ru] = rv
    return True


def class_of(n, edges, mask, x, a, b):
    """connectivity class of the marked triple {x,a,b} for forest `mask`."""
    par = list(range(n))

    def find(t):
        while par[t] != t:
            par[t] = par[par[t]]
            t = par[t]
        return t
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
    cx, ca, cb = find(x), find(a), find(b)
    xa, xb, ab = cx == ca, cx == cb, ca == cb
    if xa and xb:
        return 'J'
    if xa:
        return 'Ta'
    if xb:
        return 'Tb'
    if ab:
        return 'P'
    return 'S'


def check(n, H_edges, g, a, b, y1, y2):
    mH = len(H_edges)
    # N edges
    N_edges = list(H_edges) + [(g, y1), (g, y2)]
    mN = mH + 2
    # H^[y1] edges: H edges + transported (y1,y2)
    Ht_edges = list(H_edges) + [(y1, y2)]
    mHt = mH + 1

    dom = []
    images = {}
    cod = []
    for mask in range(1 << mN):
        if not is_forest(n, N_edges, mask):
            continue
        if mask >> mH & 1:      # contains g-y1 -> in domain
            dom.append(mask)
    for mask in range(1 << mHt):
        if is_forest(n, Ht_edges, mask):
            cod.append(mask)
    codset = set(cod)

    ok1 = ok2 = ok4 = True
    imgset = set()
    for F in dom:
        # phi:
        Fp = 0
        for i in range(mH):
            if F >> i & 1:
                Fp |= 1 << i
        # transported edge gy2 -> (y1,y2)
        if F >> (mH + 1) & 1:
            Fp |= 1 << mH
        # B1
        if Fp not in codset:
            ok1 = False
            continue
        if Fp in imgset:
            ok2 = False           # not injective
        imgset.add(Fp)
        # B4
        cF = class_of(n, N_edges, F, g, a, b)
        cFp = class_of(n, Ht_edges, Fp, y1, a, b)
        if cF != cFp:
            ok4 = False
    # B3
    B3 = (imgset == codset)
    # B2 needs |imgset| == |dom|
    B2 = (len(imgset) == len(dom))
    B1 = ok1 and True
    return dict(B1=B1, B2=B2, B3=B3, B4=ok4)


def mode_exh(nmax=5, seed=41):
    rnd = random.Random(seed)
    stat = Counter()
    fails = []
    for n in range(4, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for m in range(1, min(6, len(free)) + 1):
                for eset in itertools.combinations(free, m):
                    if m >= 5 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        r = check(n, list(eset), g, a, b, y1, y2)
                        for k, v in r.items():
                            stat[(k, v)] += 1
                        if not all(r.values()) and len(fails) < 8:
                            fails.append((n, eset, (g, a, b, y1, y2), r))
    for k in sorted(stat, key=str):
        print(k, stat[k])
    for f in fails:
        print("FAIL:", f)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)

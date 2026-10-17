# -*- coding: utf-8 -*-
"""
R1343-D -- landing test for the swap map  Phi(F_J, F_S) = (F_J - gy1, F_S + gy1).

For the negative term  -J_1 S_0  of the c1 6+2 decomposition, Phi is a
weight-preserving BIJECTION from  {(F_J,F_S): F_J in J_1, F_S in S_0}  onto the
pairs with first component = F_J - gy1, second = F_S + gy1.  Injectivity is free
(inverse: swap back).  What must be checked is LANDING: every image pair must
belong to the positive support

  allowed = {(S_1,P_0), (P_1,P_0), (P_1,T_a0), (P_1,T_b0), (P_1,S_0),
             (T_a1,P_0), (T_a1,T_b0), (T_b1,P_0), (T_b1,T_a0)}

(with (P_1,P_0) carrying multiplicity 2 from the 2 P_1 P_0 term).

This script reports the landing statistics for all pairs.

Usage: python research/r1343d_swap.py exh 5
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")


def comps_state(n, edges, mask, marks):
    """return tuple of booleans describing connectivity of `marks` (ids)."""
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
    return [find(m) for m in marks]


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


def classify(root_g, root_a, root_b):
    ga, gb, ab = root_g == root_a, root_g == root_b, root_a == root_b
    if ga and gb:
        return 'J'
    if ga:
        return 'Ta'
    if gb:
        return 'Tb'
    if ab:
        return 'P'
    return 'S'


def enum_forests_class(n, edges, s1, s2, center, other, want_class, mH):
    """enumerate (F_H mask, s1, s2) forests whose class (w.r.t. center,a,b) equals
    want_class.  center is vertex id (g or y1); other is y2's id."""
    out = []
    for F in range(1 << mH):
        if not is_forest(n, edges, F):
            continue
        # build full edge list mask over edges + star edges
        # star edges: (center, y2)         with bit mH when s2==1
        pass
    return out


def run_pair_check(n, H_edges, g, a, b, y1, y2):
    """enumerate the swap map over (F_J in J_1, F_S in S_0) and report image classes.
    Edges of N: H_edges + (g,y1) + (g,y2).
    We work with explicit masks over: H_edges [0..mH-1], e1=(g,y1) [mH], e2=(g,y2) [mH+1].
    """
    mH = len(H_edges)
    Edges = list(H_edges) + [(g, y1), (g, y2)]
    m = mH + 2

    def classfull(F, use1, use2):
        mask = F
        if use1:
            mask |= 1 << mH
        if use2:
            mask |= 1 << (mH + 1)
        if not is_forest(n, Edges, mask):
            return None, mask
        roots = comps_state(n, Edges, mask, [g, a, b])
        return classify(*roots), mask

    dist = Counter()
    illegal = 0
    tot = 0
    for F1 in range(1 << mH):
        if not is_forest(n, H_edges, F1):
            continue
        for s2 in (0, 1):
            cJ, _ = classfull(F1, True, s2 == 1)
            if cJ != 'J':
                continue
            # F_J = (F1, gy1=1, gy2=s2)  ->  first image (F1, gy1=0, gy2=s2)
            c1, _ = classfull(F1, False, s2 == 1)
            if c1 is None:
                continue
            for F2 in range(1 << mH):
                if not is_forest(n, H_edges, F2):
                    continue
                for t2 in (0, 1):
                    cS, _ = classfull(F2, False, t2 == 1)
                    if cS != 'S':
                        continue
                    # second image (F2, gy1=1, gy2=t2): legality?
                    c2, _ = classfull(F2, True, t2 == 1)
                    tot += 1
                    if c2 is None:
                        illegal += 1
                        continue
                    dist[(c1, c2)] += 1
    return dist, illegal, tot


def mode_exh(nmax=5, seed=53):
    rnd = random.Random(seed)
    alldist = Counter()
    tot_all = il_all = 0
    for n in range(4, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for mm in range(1, min(5, len(free)) + 1):
                for eset in itertools.combinations(free, mm):
                    if mm >= 5 and rnd.random() > 0.3:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        dist, illegal, tot = run_pair_check(
                            n, list(eset), g, a, b, y1, y2)
                        alldist += dist
                        tot_all += tot
                        il_all += illegal
    print("total (F_J,F_S) pairs:", tot_all, " illegal images:", il_all)
    print("image class distribution:")
    for k in sorted(alldist, key=str):
        print("  ", k, alldist[k])
    return alldist


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)

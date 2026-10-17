# -*- coding: utf-8 -*-
"""
R1343-A -- pairwise non-negativity test for c1.

Recall (R1342-d):  c1 = A'_1 A_{2|0} + A_{1|0} A'_2 - Z' S_{|0} - Z_{|0} S'
where  '  = H^[y] side  (star from y, transported edges yy')
       |0 = N - gy side (star from g, edges gy')
Both sides share the SAME H-edge set, so every forest pair splits as
(F_H, star).  Write

  sigma_* (F_H)  = star sums on the |0 side  (classes A1,A2,S,Z of {g,a,b})
  tau_*   (F_H') = star sums on the '  side  (classes A1,A2,S,Z of {y,a,b})

and the pairwise bracket

  beta(F_H, F_H') = tau_1(F_H')*sigma_2(F_H) + sigma_1(F_H)*tau_2(F_H')
                  - tau_S(F_H')*sigma_Z(F_H) - sigma_S(F_H)*tau_Z(F_H')

CONJECTURE (E2):  beta >= 0 for EVERY pair (F_H, F_H')  =>  c1 >= 0.

Value test with random positive rational weights.

Usage: python research/r1343a_pairwise.py exh 5
"""
import sys
import itertools
import random
from collections import Counter
from fractions import Fraction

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


def comp_finder(n, edges, mask):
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
    return find


def side_sums(n, H_edges, Fmask, center, a, b, star_edges, center_in_H):
    """star sums for one side.  center: g (not in H) or y (in H).
    star_edges: list of (other_endpoint, weight) available from center.
    Returns dict with keys A1,A2,S,Z -> value (sum of weights of legal stars).
    Classes are w.r.t. {center,a,b}; a,b connectivity from F_H only."""
    find = comp_finder(n, H_edges, Fmask)
    ca, cb = find(a), find(b)
    ab = ca == cb
    c_center = find(center) if center_in_H else None
    out = {'A1': Fraction(0), 'A2': Fraction(0), 'S': Fraction(0), 'Z': Fraction(0)}
    k = len(star_edges)
    for sm in range(1 << k):
        comps_used = set()
        ok = True
        w = Fraction(1)
        for i, (y2, wid) in enumerate(star_edges):
            if sm >> i & 1:
                c = find(y2)
                if c in comps_used:
                    ok = False
                    break
                if center_in_H and c == c_center:
                    ok = False      # centre already joined to this endpoint -> cycle
                    break
                comps_used.add(c)
                w *= wid
        if not ok:
            continue
        center_comps = set(comps_used)
        if center_in_H:
            center_comps.add(c_center)
        xa = ca in center_comps
        xb = cb in center_comps
        if xa and xb:
            out['Z'] += w
            continue
        if not xa and not xb:
            out['A1'] += w
            out['A2'] += w
            out['Z'] += w
            if not ab:
                out['S'] += w
        elif not xa and xb:
            out['A2'] += w
            out['Z'] += w
        else:
            out['A1'] += w
            out['Z'] += w
    return out


def pairwise_check(n, H_edges, g, a, b, y1, y2, wH, wt):
    """wH: list of weights for H edges; wt: weight of the extra edge (gy2 / y1y2)."""
    mH = len(H_edges)
    total_beta = Fraction(0)
    nneg = 0
    tot = 0
    for F1 in range(1 << mH):
        if not is_forest(n, H_edges, F1):
            continue
        for F2 in range(1 << mH):
            if not is_forest(n, H_edges, F2):
                continue
            # w(F_H)
            w1 = Fraction(1)
            for i in range(mH):
                if F1 >> i & 1:
                    w1 *= wH[i]
            w2 = Fraction(1)
            for i in range(mH):
                if F2 >> i & 1:
                    w2 *= wH[i]
            # |0 side: star from g over edge (g, y2)  [g not in H]
            s0 = side_sums(n, H_edges, F1, g, a, b, [(y2, wt)],
                           center_in_H=False)
            # ' side: star from y1 over transported edge (y1, y2)  [y1 in H]
            s1 = side_sums(n, H_edges, F2, y1, a, b, [(y2, wt)],
                           center_in_H=True)
            beta = (s1['A1'] * s0['A2'] + s0['A1'] * s1['A2']
                    - s1['S'] * s0['Z'] - s0['S'] * s1['Z'])
            tot += 1
            if beta < 0:
                nneg += 1
            total_beta += w1 * w2 * beta
    return tot, nneg, total_beta


def mode_exh(nmax=5, seed=47):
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
            for m in range(1, min(5, len(free)) + 1):
                for eset in itertools.combinations(free, m):
                    if m >= 5 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        wH = [Fraction(rnd.randint(1, 9)) for _ in range(m)]
                        wt = Fraction(rnd.randint(1, 9))
                        tot, nneg, tb = pairwise_check(
                            n, list(eset), g, a, b, y1, y2, wH, wt)
                        stat[('pair_neg', nneg > 0)] += 1
                        stat[('total_neg', tb < 0)] += 1
                        if nneg > 0 and len(fails) < 8:
                            fails.append((n, eset, (g, a, b, y1, y2), nneg, tot))
    for k in sorted(stat, key=str):
        print(k, stat[k])
    for f in fails:
        print("PAIR-NEG:", f)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)

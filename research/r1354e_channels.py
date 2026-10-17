# -*- coding: utf-8 -*-
"""
R1354-E -- channel decomposition of the residual comparison
   [d1d2](A1uv * Q)  >=  [d1d2](R * S).

Split every class X by star-edge usage s = (1[gy1],1[gy2]) of the forest:
   X = X^(10) d1 + X^(01) d2 + X^(11) d1 d2 + X^(00).
Then [d1d2](X*Y) = X^(10)Y^(01) + X^(01)Y^(10) + X^(00)Y^(11) + X^(11)Y^(00)
(channels (10,01),(01,10),(00,11),(11,00)), each a polynomial in H-edges.
Test each channel pairwise: A1uv-channel-left >= R-channel-right?

Usage: python research/r1354e_channels.py
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom


def class_shards(n, H, star, g, a, b, u, v=None, kind=None):
    """shards X^(s) for the chosen class kind; if v given, restrict u!~v.
    kind in {'A1','Q','R','S','A2','Z'}"""
    edges = H + star
    idx1, idx2 = len(H), len(H) + 1
    out = {}
    for mask in forests(n, edges):
        find = comps(n, edges, mask)
        if v is not None and find(u) == find(v):
            continue
        cg, ca, cb = find(g), find(a), find(b)
        gab, gbb, abb = cg == ca, cg == cb, ca == cb
        if gab and gbb:
            cls = "J"
        elif gab:
            cls = "Ta"
        elif gbb:
            cls = "Tb"
        elif abb:
            cls = "P"
        else:
            cls = "S"
        take = False
        if kind == 'Z':
            take = True
        elif kind == 'A1':
            take = cls in ("Tb", "P", "S")
        elif kind == 'A2':
            take = cls in ("Ta", "P", "S")
        elif kind == 'S':
            take = cls == "S"
        elif kind == 'R':
            take = cls in ("Ta", "J")
        elif kind == 'Q':
            take = cls in ("Ta", "P")
        if not take:
            continue
        s = ((mask >> idx1 & 1), (mask >> idx2 & 1))
        coord = tuple(monom(len(edges), mask)[:len(H)])
        key = (s, coord)
        out[key] = out.get(key, 0) + 1
    shards = {}
    for (s, coord), c in out.items():
        shards.setdefault(s, {})
        shards[s][coord] = shards[s].get(coord, 0) + c
    return shards


def mulP(P, Q):
    R = {}
    for e1, c1 in P.items():
        for e2, c2 in Q.items():
            ee = tuple(x + y for x, y in zip(e1, e2))
            R[ee] = R.get(ee, 0) + c1 * c2
    return {k: v for k, v in R.items() if v != 0}


def ge_coeff(P, Q):
    keys = set(P) | set(Q)
    fails = [k for k in keys if P.get(k, 0) < Q.get(k, 0)]
    return fails


def probe(n, H, star, g, a, b, u, v):
    kA1 = class_shards(n, H, star, g, a, b, u, v, 'A1')
    kQ = class_shards(n, H, star, g, a, b, u, v, 'Q')
    kR = class_shards(n, H, star, g, a, b, u, v, 'R')
    kS = class_shards(n, H, star, g, a, b, u, v, 'S')
    # Q and S are full (no u!~v) versions:
    kQf = class_shards(n, H, star, g, a, b, None, None, 'Q')
    kSf = class_shards(n, H, star, g, a, b, None, None, 'S')
    S00 = (0, 0)
    res = {}
    for (sl, sr) in ((1, 0), (0, 1)):  # channels (10,01),(01,10)
        pass
    channels = {
        "10_01": (((1, 0), (0, 1)), ((1, 0), (0, 1))),
        "01_10": (((0, 1), (1, 0)), ((0, 1), (1, 0))),
        "00_11": (((0, 0), (1, 1)), ((0, 0), (1, 1))),
        "11_00": (((1, 1), (0, 0)), ((1, 1), (0, 0))),
    }
    out = {}
    for name, ((ls1, ls2), (rs1, rs2)) in channels.items():
        L = mulP(kA1.get(ls1, {}), kQf.get(ls2, {}))
        R = mulP(kR.get(rs1, {}), kSf.get(rs2, {}))
        fails = ge_coeff(L, R)
        out[name] = (len(fails), L, R)
    return out


def main():
    random.seed(7)
    results = {}
    cases = [
        (8, [(0, 1), (1, 2), (2, 0), (2, 3), (2, 4), (2, 5), (4, 6)],
         7, 0, 1, 2, 3),
        (7, [(0, 1), (1, 2), (2, 0), (2, 3), (2, 4), (1, 5)],
         6, 0, 1, 2, 3),
        (7, [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4), (1, 5), (5, 6)],
         6, 0, 1, 2, 3),
    ]
    for ci, (n, H, g, a, b, y1, y2) in enumerate(cases):
        star = [(g, y1), (g, y2)]
        # choose u,v: two ordinary vertices non-adjacent in H
        verts = [x for x in range(n) if x not in (g, a, b, y1, y2)]
        found = None
        for uu, vv in itertools.combinations(verts, 2):
            if (min(uu, vv), max(uu, vv)) not in H and \
               (min(uu, vv), max(uu, vv)) not in [(min(x, y), max(x, y))
                                                  for (x, y) in H]:
                found = (uu, vv)
                break
        if not found:
            print(f"case {ci}: no suitable u,v")
            continue
        u, v = found
        res = probe(n, H, star, g, a, b, u, v)
        print(f"case {ci} (u,v)={found}:",
              {k: v2[0] for k, v2 in res.items()})
        results[ci] = res
    # total per channel
    tot = {}
    for ci, res in results.items():
        for k, v2 in res.items():
            tot[k] = tot.get(k, 0) + v2[0]
    print("== channel fail totals ==", tot)


if __name__ == "__main__":
    main()

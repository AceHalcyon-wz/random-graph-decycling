# -*- coding: utf-8 -*-
"""R1717-D: are the two surviving induction shapes (GE)/(DC) also circular?

(GE): exists e in E with S(U) <= S(U-e).
(DC): exists e in E with S(U) <= S(U-e) + S(U/e)   (Tutte-type recursion).

If for every U some edge satisfies the *homogeneous* version 0 <= S(U-e)+S(U/e)
(resp. 0 <= S(U-e)) for structural/trivial reasons, then the shape is again
equivalent to (CS) instead of being a weaker induction step.

Here we measure, for every instance, max_e [S(U-e)+S(U/e)] and max_e S(U-e).
Convention: only edges with at most one terminal endpoint are usable; a
contraction that merges two terminals is skipped.
"""
from __future__ import annotations

import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1717_sigma import S_of  # noqa: E402


def usable(e, tri):
    return len(set(e) & set(tri)) <= 1


def contract(n, edges, e, tri):
    """contract edge e=(u,v) -> new graph on n-1 vertices (v removed, merged into u)."""
    u, v = e
    out = []
    for (x, y) in edges:
        if (x, y) == (u, v) or (x, y) == (v, u):
            continue
        xx = u if x == v else x
        yy = u if y == v else y
        out.append((xx, yy))
    mp = {}
    nxt = 0
    for w in range(n):
        if w == v:
            continue
        mp[w] = nxt
        nxt += 1
    mp[v] = mp[u]
    out2 = [(mp[x], mp[y]) for (x, y) in out]
    newtri = tuple(mp[t] for t in tri)
    assert len(set(newtri)) == 3, (tri, e, newtri)
    return n - 1, out2, newtri


def drop(n, edges, e):
    return [f for f in edges if f != e and f != (e[1], e[0])]


def main():
    random.seed(23)
    rows = []
    for _ in range(300):
        n = random.randint(4, 7)
        tri = tuple(random.sample(range(n), 3))
        m = random.randint(1, min(2 * n - 4, 10))
        edges = []
        for _ in range(m):
            u = random.randrange(n)
            v = random.randrange(n)
            while v == u:
                v = random.randrange(n)
            edges.append((u, v))
        S0 = S_of(n, edges, tri)
        bestDC = None
        bestGE = None
        for e in set(tuple(sorted(f)) for f in edges):
            if not usable(e, tri):
                continue
            ed = drop(n, edges, e)
            Sd = S_of(n, ed, tri)
            if bestGE is None or Sd > bestGE:
                bestGE = Sd
            nc, ec, tc = contract(n, edges, e, tri)
            Sc = S_of(nc, ec, tc)
            val = Sd + Sc
            if bestDC is None or val > bestDC:
                bestDC = val
        rows.append((n, m, S0, bestGE, bestDC))
    ge_ok = sum(1 for r in rows if r[3] is not None and r[2] <= r[3])
    dc_ok = sum(1 for r in rows if r[4] is not None and r[2] <= r[4])
    ge_triv = sum(1 for r in rows if r[3] is not None and r[3] >= 0)
    dc_triv = sum(1 for r in rows if r[4] is not None and r[4] >= 0)
    nn = sum(1 for r in rows if r[3] is not None)
    print("rows with usable edges: %d" % nn)
    print("(GE) S(U) <= max_e S(U-e)      : %d / %d" % (ge_ok, nn))
    print("(DC) S(U) <= max_e [Sd+Sc]     : %d / %d" % (dc_ok, nn))
    print("max_e S(U-e) >= 0  (homog. GE) : %d / %d" % (ge_triv, nn))
    print("max_e [Sd+Sc] >= 0 (homog. DC) : %d / %d" % (dc_triv, nn))
    print("\nfailures of (DC):")
    c = 0
    for r in rows:
        if r[4] is not None and r[2] > r[4] and c < 8:
            print("   n=%d m=%d S=%d maxGE=%s maxDC=%s" % (r[0], r[1], r[2], r[3], r[4]))
            c += 1
    print("\nfailures of (GE):")
    c = 0
    for r in rows:
        if r[3] is not None and r[2] > r[3] and c < 8:
            print("   n=%d m=%d S=%d maxGE=%s maxDC=%s" % (r[0], r[1], r[2], r[3], r[4]))
            c += 1


if __name__ == '__main__':
    main()

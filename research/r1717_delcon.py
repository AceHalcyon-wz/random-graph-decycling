# -*- coding: utf-8 -*-
"""R1717-G: exact single-edge deletion/contraction calculus for S.

For an edge e0 = {x,y} with no terminal endpoint, and chi in Gamma(U-e0)
(a : x nsim_A y, b : x nsim_B y):

  S(U)      - S(U-e0) = sum_chi [ a*delta_A + b*delta_B + (a+b-1)*eta ]
  S(U/e0)             = sum_chi [ a*b*eta ]                     (types preserved)

hence the Tutte-type shape (DC) for this edge is *equivalent* to

  sum_chi [ a*delta_A + b*delta_B - (1-a)(1-b)*eta ] <= 0.

delta_A / delta_B are the tabulated functions of R1717-A evaluated at the
single pair {x,y}.
"""
from __future__ import annotations

import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, eta_of  # noqa: E402
from r1717_sigma import (S_of, part_of, typ, S_, T1_, T2_, P_, I_)  # noqa: E402


def typ_after(part, x, y, tri):
    if part[x] == part[y]:
        return typ(part, tri)
    lx, ly = part[x], part[y]
    return typ(tuple(lx if p == ly else p for p in part), tri)


def contract(n, edges, e0, tri, idx):
    x, y = e0
    u, v = min(x, y), max(x, y)
    out = [f for k, f in enumerate(edges) if k != idx]
    mp, nxt = {}, 0
    for w in range(n):
        if w == v:
            continue
        mp[w] = nxt
        nxt += 1
    mp[v] = mp[u]
    out2 = [(mp[a], mp[b]) for (a, b) in out]
    newtri = tuple(mp[t] for t in tri)
    assert len(set(newtri)) == 3
    return n - 1, out2, newtri


def delta_terms(pa, pb, tri, x, y):
    """return (a, b, deltaA, deltaB) for the single pair {x,y}."""
    g, a_, b_ = tri
    ta = typ(pa, tri)
    tb = typ(pb, tri)
    aa = 1 if pa[x] != pa[y] else 0
    bb = 1 if pb[x] != pb[y] else 0
    dA = dB = 0
    if aa:
        ta2 = typ_after(pa, x, y, tri)
        dA = eta_of(ta2, tb) - eta_of(ta, tb)
    if bb:
        tb2 = typ_after(pb, x, y, tri)
        dB = eta_of(ta, tb2) - eta_of(ta, tb)
    return aa, bb, dA, dB


def check(n, edges, tri):
    """returns list of (e0, lhs_del, rhs_del, S_contract, pred_contract, dc_lhs, dc_rhs)"""
    S0 = S_of(n, edges, tri)
    res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    # NOTE: colourings of U-e0 are colourings of U with e0 "free"; enumerate on U-e0
    out = []
    for idx, e0 in enumerate(edges):
        if set(e0) & set(tri):
            continue  # only edges with no terminal endpoint
        nU = S_of(n, edges, tri)
        ed = [f for k, f in enumerate(edges) if k != idx]
        Sdel = S_of(n, ed, tri)
        nc, ec, tc = contract(n, edges, e0, tri, idx)
        Scon = S_of(nc, ec, tc)
        r2 = enumerate_valid(n, ed, want_masks=False, dedupe=True)
        dsum = 0
        csum = 0
        for (ka, kb), w in r2['dist'].items():
            pa = part_of(ka, n)
            pb = part_of(kb, n)
            aa, bb, dA, dB = delta_terms(pa, pb, tri, e0[0], e0[1])
            eta = eta_of(typ(pa, tri), typ(pb, tri))
            dsum += w * (aa * dA + bb * dB + (aa + bb - 1) * eta)
            csum += w * (aa * bb * eta)
        out.append((e0, nU - Sdel, dsum, Scon, csum, nU - Sdel - Scon))
    return out


def main():
    random.seed(44)
    bad1 = bad2 = bad3 = 0
    tot = 0
    dc_viol = 0
    for _ in range(120):
        n = random.randint(5, 7)
        tri = tuple(random.sample(range(n), 3))
        m = random.randint(3, min(2 * n - 4, 10))
        edges = []
        for _ in range(m):
            u = random.randrange(n)
            v = random.randrange(n)
            while v == u:
                v = random.randrange(n)
            edges.append((u, v))
        rows = check(n, edges, tri)
        for (e0, d1, d2, Scon, csum, dc) in rows:
            tot += 1
            if d1 != d2:
                bad1 += 1
                if bad1 <= 5:
                    print("DEL MISMATCH n=%d e=%s %d vs %d" % (n, e0, d1, d2))
            if Scon != csum:
                bad2 += 1
                if bad2 <= 5:
                    print("CON MISMATCH n=%d e=%s Scon=%d pred=%d edges=%s tri=%s"
                          % (n, e0, Scon, csum, edges, tri))
            if dc > 0:
                dc_viol += 1
    print("edges tested: %d ; deletion mismatches: %d ; contraction mismatches: %d ; DC violations: %d"
          % (tot, bad1, bad2, dc_viol))


if __name__ == '__main__':
    main()

# -*- coding: utf-8 -*-
"""
R1343-F -- cross-check gate for the C11 two-sided translation (R1343-c).

C11 = A'_1^{()} A''_2^{()} + A''_1^{()} A'_2^{()} + Z_H (A'_1^{(12)} + A''_2^{(12)})
      - Z'^{()} S''^{()} - Z''^{()} S'^{()} - Z'^{(12)} Z^d_H - Z_H S''^{(12)}

Key simplification: H^[y1] and H^[y2] are the SAME graph H^+ = H + (y1,y2).
'' and '' differ only by the marked CENTRE (y1 vs y2).

Each quantity is a sum over forests of H^+ split by
  (extra edge (y1,y2) present / absent) x (connectivity class of {centre,a,b}).

Check C11 (via Dg engine) against the RHS evaluated at random rational weights.

Usage: python research/r1343f_xcheck_c11.py
"""
import sys
import itertools
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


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


def finder(n, edges, mask):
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


def side_sums(n, H_edges, centre, a, b, wts, extra_idx, want_extra):
    """sums over forests of H+ = H_edges + extra edge, restricted to
    'extra in F' = want_extra;  classes w.r.t. {centre,a,b}.
    returns dict A1,A2,S,Z."""
    Edges = list(H_edges) + [('X', 'X')]   # placeholder for extra edge
    m = len(H_edges)
    out = {'A1': Fraction(0), 'A2': Fraction(0), 'S': Fraction(0), 'Z': Fraction(0)}
    # extra edge is actually between y1,y2 -- caller passes its endpoints via wts[-1]
    # we handle it as edge index m
    E = list(H_edges) + [(None, None)]  # will be replaced below
    return out  # (not used; the real helper is below)


def two_sides(n, H_edges, extra, centre, a, b, wts):
    """Returns dict of four sums: (extra present/absent) x (class) as list.
    classes: A1 = center !~ b, A2 = center !~ a, S = center|a|b (all separate), Z = all."""
    Edges = list(H_edges) + [extra]
    m = len(Edges)
    me = m - 1
    out = {}
    for present in (0, 1):
        d = {'A1': Fraction(0), 'A2': Fraction(0), 'S': Fraction(0), 'Z': Fraction(0)}
        for mask in range(1 << m):
            if (mask >> me) & 1 != present:
                continue
            if not is_forest(n, Edges, mask):
                continue
            find = finder(n, Edges, mask)
            cc, ca, cb = find(centre), find(a), find(b)
            xa, xb, ab = cc == ca, cc == cb, ca == cb
            w = Fraction(1)
            for i in range(m):
                if mask >> i & 1:
                    w *= wts[i]
            if xa and xb:
                d['Z'] += w
            elif xa:
                # centre ~ a, centre !~ b  -> class T_a -> belongs to A1 (= S+P+T_a)
                d['Z'] += w
                d['A1'] += w
            elif xb:
                # centre ~ b, centre !~ a  -> class T_b -> belongs to A2 (= S+P+T_b)
                d['Z'] += w
                d['A2'] += w
            else:
                d['Z'] += w
                d['A1'] += w
                d['A2'] += w
                if not ab:
                    d['S'] += w
        out[present] = d
    return out


def check(name, n, H_edges, extra, g, a, b, y1, y2, wH, wt):
    mH = len(H_edges)
    # C11 via engine: [d1 d2] Dg at (wH, 0, 0)
    Dg, _ = Dg_poly(n, list(H_edges), g, a, b, [y1, y2])
    C11 = Fraction(0)
    for e, c in Dg.items():
        if e[mH] == 1 and e[mH + 1] == 1:
            t = Fraction(c)
            for i, ex in enumerate(e[:mH]):
                if ex:
                    t *= wH[i] ** ex
            C11 += t

    wts = list(wH) + [Fraction(1)]   # coefficient basis: transported-edge weight set to 1
    s1 = two_sides(n, H_edges, extra, y1, a, b, wts)   # centre y1
    s2 = two_sides(n, H_edges, extra, y2, a, b, wts)   # centre y2

    # Z_H, Z^d_H (forests WITHOUT the extra edge)
    Edges = list(H_edges)
    ZH = Fraction(0)
    ZdH = Fraction(0)
    for mask in range(1 << mH):
        if not is_forest(n, Edges, mask):
            continue
        find = finder(n, Edges, mask)
        w = Fraction(1)
        for i in range(mH):
            if mask >> i & 1:
                w *= wH[i]
        ZH += w
        if find(a) != find(b):
            ZdH += w

    lhs = C11
    rhs = (s1[0]['A1'] * s2[0]['A2'] + s2[0]['A1'] * s1[0]['A2']
           + ZH * (s1[1]['A1'] + s2[1]['A2'])
           - s1[0]['Z'] * s2[0]['S'] - s2[0]['Z'] * s1[0]['S']
           - s1[1]['Z'] * ZdH - ZH * s2[1]['S'])
    print(f"{name}: C11 = {lhs}   RHS = {rhs}   MATCH: {lhs == rhs}")
    return lhs == rhs


def main():
    # C4: H edges (1,3)=2,(3,2)=3,(2,4)=5,(4,1)=7; extra (3,4)=11 (y1=3,y2=4)
    H = [(1, 3), (3, 2), (2, 4), (4, 1)]
    wH = [Fraction(2), Fraction(3), Fraction(5), Fraction(7)]
    check("C4", 5, H, (3, 4), 0, 1, 2, 3, 4, wH, Fraction(11))
    # iso: H=(1,2); extra (3,4)
    check("iso", 5, [(1, 2)], (3, 4), 0, 1, 2, 3, 4, [Fraction(5)], Fraction(3))
    # A: H=(1,3),(2,3),(3,4); extra (3,4) already in H? A uses y1=3,y2=4 with edge (3,4) in H.
    # For A the transport edge (y1,y2)=(3,4) is ALREADY an H edge -> parallel edge
    check("A(par)", 5, [(1, 3), (2, 3), (3, 4)], (3, 4), 0, 1, 2, 3, 4,
          [Fraction(2), Fraction(3), Fraction(5)], Fraction(7))
    # D: star (3,1),(3,2),(3,4); extra (3,4)
    check("D(par)", 5, [(3, 1), (3, 2), (3, 4)], (3, 4), 0, 1, 2, 3, 4,
          [Fraction(2), Fraction(3), Fraction(5)], Fraction(7))


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R1717-A: exact identity for Sigma(U) = sum_{e not in E(U)} [S(U+e) - S(U)].

Definitions (r1518s_engine, verified):
  Gamma(U) = {2-colourings E=A sqcup B, both forests},
  eta(tA,tB) = [tA=S][tB=I] - [tA=T1][tB=T2] - [tA=P][tB!=I],
  S(U) = sum_{chi in Gamma(U)} eta,  Delta = S + c_PS + c_PP.

For a partition P write Q_P(u,v) = #{non-edge pairs {x,y}: x in block of u,
y in block of v} (0 if u,v in the same block).

delta_A (merge inside A; only merges of two *terminal* blocks change tA):
   tB=I          : tA=S -> -1 on (Qga+Qgb+Qab);              else 0
   tB=T2         : tA=S -> -1 on (Qga+Qab); tA=T1 -> +1 on Q(g,b);
                   tA=P -> +1 on Q(a,g);                     else 0
   tB in {S,T1,P}: tA=S -> -1 on Qab; tA=P -> +1 on Q(a,g);  else 0
delta_B (merge inside B):
   tA=S  : tB has 2 terminal blocks -> +1 on M_B;            else 0
   tA=T1 : tB=T2 -> +1 on M_B;  tB=S -> -1 on Q_B(g,b);      else 0
   tA=P  : tB has 2 terminal blocks -> +1 on M_B;            else 0
   tA in {T2,I}: 0

Summing (a+b-1)*eta over all non-edges gives eta*(N_A+N_B-N).  Hence

Sigma(U) = sum_chi { eta*(N_A + N_B - N) + SigmaA + SigmaB }.
"""
from __future__ import annotations

import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, eta_of  # noqa: E402

S_, T1_, T2_, P_, I_ = 0, 1, 2, 3, 4


def part_of(pack, n):
    return tuple((pack >> (4 * v)) & 15 for v in range(n))


def typ(part, tri):
    g, a, b = tri
    if part[g] == part[a] and part[g] == part[b]:
        return I_
    if part[g] == part[a]:
        return T1_
    if part[g] == part[b]:
        return T2_
    if part[a] == part[b]:
        return P_
    return S_


def nonedges(n, edges):
    have = set(tuple(sorted(e)) for e in edges)
    return [(x, y) for x in range(n) for y in range(x + 1, n) if (x, y) not in have]


def S_of(n, edges, tri):
    res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    tot = 0
    for (ka, kb), w in res['dist'].items():
        tot += w * eta_of(typ(part_of(ka, n), tri), typ(part_of(kb, n), tri))
    return tot


def Q(P, NE, u, v):
    if P[u] == P[v]:
        return 0
    return sum(1 for (x, y) in NE if {P[x], P[y]} == {P[u], P[v]})


def MB(P, NE, g, a, b):
    if len({P[g], P[a], P[b]}) != 2:
        return 0
    return max(Q(P, NE, g, a), Q(P, NE, g, b), Q(P, NE, a, b))


def per_colouring(n, edges, tri):
    res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    NE = nonedges(n, edges)
    N = len(NE)
    g, a, b = tri
    out = []
    for (ka, kb), w in res['dist'].items():
        pa = part_of(ka, n)
        pb = part_of(kb, n)
        ta = typ(pa, tri)
        tb = typ(pb, tri)
        eta = eta_of(ta, tb)
        NA = sum(1 for (x, y) in NE if pa[x] != pa[y])
        NB = sum(1 for (x, y) in NE if pb[x] != pb[y])
        Qga, Qgb, Qab = Q(pa, NE, g, a), Q(pa, NE, g, b), Q(pa, NE, a, b)
        QP = Q(pa, NE, a, g)
        s = eta * (NA + NB - N)
        if ta == S_:
            if tb == I_:
                s -= Qga + Qgb + Qab
            elif tb == T2_:
                s -= Qga + Qab
            else:
                s -= Qab
        elif ta == T1_:
            if tb == T2_:
                s += Qgb
        elif ta == P_:
            if tb != I_:
                s += QP
        if ta == S_:
            s += MB(pb, NE, g, a, b)
        elif ta == T1_:
            if tb == T2_:
                s += MB(pb, NE, g, a, b)
            elif tb == S_:
                s -= Q(pb, NE, g, b)
        elif ta == P_:
            s += MB(pb, NE, g, a, b)
        out.append(dict(w=w, ta=ta, tb=tb, eta=eta, s=s))
    return out, N


def Sigma_identity(n, edges, tri):
    rs, _ = per_colouring(n, edges, tri)
    return sum(r['w'] * r['s'] for r in rs)


def Sigma_direct(n, edges, tri):
    S0 = S_of(n, edges, tri)
    return sum(S_of(n, edges + [(x, y)], tri) - S0 for (x, y) in nonedges(n, edges))


def main():
    random.seed(3)
    bad = tot = 0
    for _ in range(300):
        n = random.randint(4, 7)
        tri = tuple(random.sample(range(n), 3))
        m = random.randint(0, min(2 * n - 4, 10))
        edges = []
        for _ in range(m):
            u = random.randrange(n)
            v = random.randrange(n)
            while v == u:
                v = random.randrange(n)
            edges.append((u, v))
        si = Sigma_identity(n, edges, tri)
        sd = Sigma_direct(n, edges, tri)
        tot += 1
        if si != sd:
            bad += 1
            if bad <= 8:
                print("MISMATCH n=%d m=%d tri=%s id=%d dir=%d" % (n, m, tri, si, sd))
    print("bad=%d / %d" % (bad, tot))


if __name__ == '__main__':
    main()

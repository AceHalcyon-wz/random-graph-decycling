# -*- coding: utf-8 -*-
"""
R1341-H -- split-domain test for the Omega closed form (G'' conjecture).

Decomposition of  Omega = II*(I+II+III+IV) + III*IV - I*V :

CASE 1 {x in a different graph-component than a AND b}:
    Omega = Z(K)^2 * A0 * B0   (K = component of x, A0/B0 = a-nsim-b / a-sim-b
    forest sums of the rest)  -- coefficientwise >= 0.  (hand-proved)

CASE 2 {x shares a graph component with a or with b}:
    CONJECTURE G'':  Omega = Zc(H-x) * Z(H-x)

This script tests both claims coefficientwise on exhaustive small graphs.

Usage: python research/r1341h_omega_split.py exh 6 7
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import (forests, comps, monom, padd, psub,
                                      pmulpoly)
from r1341e_zeta_ineq import zeta, paddpoly
from r1341g_omega_closed import omega, ZK


def graph_component(n, edges, v):
    adj = {u: set() for u in range(n)}
    for (u, w) in edges:
        adj[u].add(w)
        adj[w].add(u)
    seen = {v}
    stack = [v]
    while stack:
        t = stack.pop()
        for y in adj[t]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return seen


def embed(pred, eset, keep):
    """embed polynomial on H-x back into the H coordinate system."""
    mm = len(eset)
    pred2 = {}
    for e, c in pred.items():
        ev = [0] * mm
        for j, k in enumerate(keep):
            ev[k] = e[j]
        padd(pred2, tuple(ev), c)
    return pred2


def case1_pred(n, eset, a, b, x):
    """B0 * Z(K)^2 * Z(H0) where K = component of x; a,b both outside K."""
    K = graph_component(n, eset, x)
    H0v = [v for v in range(n) if v not in K]
    idxK = {v: i for i, v in enumerate(sorted(K))}
    Ke = [(idxK[u], idxK[v]) for (u, v) in eset if u in K and v in K]
    mK = len(Ke)
    ZKpoly = {}
    for mask in forests(len(K), Ke):
        padd(ZKpoly, monom(mK, mask))
    idx0 = {v: i for i, v in enumerate(H0v)}
    H0e = [(idx0[u], idx0[v]) for (u, v) in eset if u in idx0 and v in idx0]
    m0 = len(H0e)
    B0 = {}
    ZH0 = {}
    if a in idx0 and b in idx0:
        for mask in forests(len(H0v), H0e):
            find = comps(len(H0v), H0e, mask)
            e = monom(m0, mask)
            padd(ZH0, e)
            if find(idx0[a]) == find(idx0[b]):
                padd(B0, e)
    else:
        return None
    keep = [i for i, (u, v) in enumerate(eset) if u not in K and v not in K]
    keepK = [i for i, (u, v) in enumerate(eset) if u in K and v in K]
    ZKemb = embed(ZKpoly, eset, keepK)
    B0emb = embed(B0, eset, keep)
    ZH0emb = embed(ZH0, eset, keep)
    return pmulpoly(pmulpoly(ZKemb, ZKemb), pmulpoly(B0emb, ZH0emb))


def mode_split(nmax=6, mmax=7, seed=13):
    rnd = random.Random(seed)
    stat = Counter()
    worst = []
    worst2 = []
    for n in range(3, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for m in range(1, min(mmax, len(allp)) + 1):
            for eset in itertools.combinations(allp, m):
                if m >= 6 and rnd.random() > 0.35:
                    continue
                for a, b, x in itertools.permutations(range(n), 3):
                    if a > b:
                        continue
                    edges = list(eset)
                    CA = graph_component(n, edges, a)
                    CB = graph_component(n, edges, b)
                    CX = graph_component(n, edges, x)
                    if x not in CA and x not in CB:
                        cls = 'case1'
                    else:
                        cls = 'case2'
                    Om = omega(n, edges, a, b, x)
                    if cls == 'case1':
                        P = case1_pred(n, edges, a, b, x)
                    else:
                        idx = {v: i for i, v in
                               enumerate(v for v in range(n) if v != x)}
                        Ke = [(idx[u], idx[v]) for (u, v) in edges
                              if u != x and v != x]
                        Z, Zc = ZK(n - 1, Ke, idx[a], idx[b])
                        pred = pmulpoly(Zc, Z)
                        keep = [i for i, e in enumerate(edges) if x not in e]
                        P = embed(pred, edges, keep)
                    ok = (Om == P)
                    stat[(cls, ok)] += 1
                    if not ok and len(worst) < 8 and cls == 'case2':
                        worst.append((cls, n, edges, (a, b, x)))
                    if not ok and len(worst2) < 4 and cls == 'case1':
                        worst2.append((cls, n, edges, (a, b, x)))
    for k in sorted(stat):
        print(k, stat[k])
    for w in worst2:
        print("MISMATCH-case1:", w)
    for w in worst:
        print("MISMATCH-case2:", w)
    return stat


if __name__ == "__main__":
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    mmax = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    mode_split(nmax, mmax)

# -*- coding: utf-8 -*-
"""R1722-A: how far does log-supermodularity of the minor lattice extend?

For k distinguished edges F = {e_1..e_k} and S subset of positions, put
    z_S = Z( (G contracted along S) with the other distinguished edges deleted )
(the forest polynomial).  Kahn k=2 is exactly
    z_{10} z_{01} >= z_{00} z_{11}        (k = 2, |S triangle T| = 2).
Here we test the full lattice inequality

    z_S * z_T  >=  z_{S u T} * z_{S n T}      for all S,T,

coefficientwise, for k = 2, 3, 4.  Failure at k = 3 means Kahn is a rank-2
phenomenon (and pinpoints the smallest obstruction).

Minors are built with a union-find over ORIGINAL vertices, so the result is
independent of processing order and immune to index drift.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1720a_plucker import pmul, psub  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.p[a] = b


def forest_poly(n, edges):
    m = len(edges)
    poly = [0] * (m + 1)
    par = list(range(n))
    hist = []

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    def dfs(i, k):
        if i == m:
            poly[k] += 1
            return
        dfs(i + 1, k)
        u, v = edges[i]
        ru, rv = find(u), find(v)
        if ru != rv:
            par[ru] = rv
            hist.append((ru, rv))
            dfs(i + 1, k + 1)
            a, b = hist.pop()
            par[a] = a

    dfs(0, 0)
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def z_S(n, edges, F, S):
    """contract edges of F indexed by S, delete the other F-edges, keep all else."""
    uf = DSU(n)
    for j in S:
        u, v = edges[F[j]]
        if uf.find(u) == uf.find(v):
            return [0]          # S already contains a cycle: no forest can contain it
        uf.union(u, v)
    keep = [i for i in range(len(edges)) if (i in F and F.index(i) in S) or (i not in F)]
    # relabel
    lab = {}
    new = []
    for i in keep:
        u, v = edges[i]
        a, b = uf.find(u), uf.find(v)
        if a == b:
            continue
        for x in (a, b):
            if x not in lab:
                lab[x] = len(lab)
        new.append((lab[a], lab[b]))
    return forest_poly(max(len(lab), 1), new)


def lattice_violations(n, edges, F, k):
    zs = {}
    for r in range(k + 1):
        for S in itertools.combinations(range(k), r):
            zs[frozenset(S)] = z_S(n, edges, F, set(S))
    viol = []
    keys = list(zs)
    for A, B in itertools.combinations(keys, 2):
        U, I = A | B, A & B
        lhs = pmul(zs[A], zs[B])
        rhs = pmul(zs[U], zs[I])
        d = psub(lhs, rhs)
        if any(c < 0 for c in d):
            viol.append((sorted(A), sorted(B), sorted(I), sorted(U), d))
    return viol


def main():
    rng = random.Random(2027)
    tests = [("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
             ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
             ("W4", 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)]),
             ("Q3", 8, [(v, v ^ (1 << k)) for v in range(8) for k in range(3) if v < (v ^ (1 << k))])]
    for _ in range(6):
        n = rng.randint(4, 6)
        m = rng.randint(5, 9)
        edges = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            edges.append((u, v))
        tests.append(("rand", n, edges))

    summary = []
    for (tag, n, edges) in tests:
        line = [tag, "n=%d m=%d" % (n, len(edges))]
        for k in (2, 3, 4):
            if len(edges) < k + 2:
                line.append("k=%d: skip" % k)
                continue
            nv = 0
            ncase = 0
            worst = None
            for F in list(itertools.combinations(range(len(edges)), k))[:8]:
                v = lattice_violations(n, edges, list(F), k)
                ncase += 1
                nv += len(v)
                if v and (worst is None or len(v) > len(worst[1])):
                    worst = (F, v)
            line.append("k=%d: %d viol / %d edge-sets" % (k, nv, ncase))
            if worst is not None:
                F, v = worst
                a = v[0]
                line.append("   e.g. F=%s A=%s B=%s  %s" % (F, a[0], a[1], a[4]))
        print("\n".join(line), flush=True)
        summary.append(line)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1722a_lattice.json'), 'w', encoding='utf-8') as fh:
        json.dump(summary, fh, indent=2, default=str)


if __name__ == '__main__':
    main()

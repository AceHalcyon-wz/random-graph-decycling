# -*- coding: utf-8 -*-
"""R1724-B: exact block-cut-tree transfer for the pseudoforest partition function.

Zpf_G(t) = sum over pseudoforests A of t^|A|.

Because cycles live inside 2-connected blocks, beta(A) = sum_B beta(A_B), so a
component of A is a subtree of the block-cut tree glued at *touched* cut
vertices and must satisfy beta <= 1.  Hence Zpf is a tree DP with a 3-state
interface at each cut vertex:

    0 : cut vertex untouched by the processed side
    1 : touched, the component's accumulated beta is 0
    2 : touched, accumulated beta is 1

Per block the transfer enumerates A_B (2^|E(B)| subsets) and aggregates the
children's messages through the local components of A_B.  Interface state = 3
values independent of the graph; per-block cost 2^|E(B)| * 3^{#cut(B)}.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import networkx as nx

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


# ---------------------------------------------------------------- polynomials
def pmul(a, b):
    if not a or not b:
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def padd(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def pshift(a, k):
    return [0] * k + list(a) if any(a) else [0]


# ---------------------------------------------------------------- brute force
def beta_components(n, edges, mask):
    par = list(range(n))
    ec = [0] * n
    vc = [1] * n

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            a, b = find(u), find(v)
            if a != b:
                par[a] = b
                ec[b] += ec[a] + 1
                vc[b] += vc[a]
            else:
                ec[b] += 1
    return [ec[v] - vc[v] + 1 for v in range(n) if find(v) == v]


def Zpf_brute(n, edges):
    poly = [0] * (len(edges) + 1)
    for mask in range(1 << len(edges)):
        if all(b <= 1 for b in beta_components(n, edges, mask)):
            poly[bin(mask).count('1')] += 1
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


# ---------------------------------------------------------------- block DP
def _comps(verts, eidx, edges):
    """local components of the subgraph: list of (vertex set, beta)."""
    par = {v: v for v in verts}
    ec = {v: 0 for v in verts}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in eidx:
        u, v = edges[i]
        a, b = find(u), find(v)
        if a != b:
            par[a] = b
            ec[b] += ec[a] + 1
        else:
            ec[b] += 1
    comp = {}
    for v in verts:
        comp.setdefault(find(v), set()).add(v)
    return [(vs, ec[r] - len(vs) + 1) for r, vs in comp.items()]


def _zpf_connected(G):
    nodes = sorted(G.nodes())
    idx = {v: i for i, v in enumerate(nodes)}
    edges = [(idx[u], idx[v]) for (u, v) in G.edges()]
    blocks = []
    for bs in nx.biconnected_components(G):
        vs = {idx[v] for v in bs}
        es = [i for i, (u, v) in enumerate(edges) if u in vs and v in vs]
        blocks.append((vs, es))
    cnt = {}
    for vs, es in blocks:
        for v in vs:
            cnt[v] = cnt.get(v, 0) + 1
    cut = {v for v, c in cnt.items() if c >= 2}
    blocks_of_cut = {}
    for bi, (vs, es) in enumerate(blocks):
        for v in vs:
            if v in cut:
                blocks_of_cut.setdefault(v, []).append(bi)

    memo = {}

    def solve(bi, parent_cut):
        key = (bi, parent_cut)
        if key in memo:
            return memo[key]
        vs, es = blocks[bi]
        children = sorted([v for v in vs if v in cut and v != parent_cut])
        cmsg = {}
        for v in children:
            a0, a1, a2 = [1], [0], [0]
            for bj in blocks_of_cut[v]:
                if bj == bi:
                    continue
                m0, m1, m2 = solve(bj, v)
                n0 = pmul(a0, m0)
                n1 = padd(padd(pmul(a1, m0), pmul(a0, m1)), pmul(a1, m1))
                n2 = padd(padd(pmul(a2, m0), pmul(a0, m2)),
                          padd(pmul(a1, m2), pmul(a2, m1)))
                a0, a1, a2 = n0, n1, n2
            cmsg[v] = [a0, a1, a2]
        res = [[0], [0], [0]]
        for r in range(len(es) + 1):
            for sub in itertools.combinations(es, r):
                comps = _comps(vs, sub, edges)
                where = {}
                for ci, (cvs, cb) in enumerate(comps):
                    for v in cvs:
                        if v in cut:
                            where[v] = ci
                if parent_cut is not None and parent_cut not in where:
                    w = [1]
                    for v in children:
                        m = cmsg[v]
                        w = pmul(w, padd(padd(m[0], m[1]), m[2]))
                    res[0] = padd(res[0], pshift(w, r))
                    continue
                for combo in itertools.product([0, 1, 2], repeat=len(children)):
                    budget = {}
                    weight = [1]
                    dead = False
                    for v, s in zip(children, combo):
                        weight = pmul(weight, cmsg[v][s])
                        if weight == [0]:
                            dead = True
                            break
                        if s > 0:
                            ci = where.get(v, -1)
                            budget[ci] = budget.get(ci, 0) + (s - 1)
                    if dead:
                        continue
                    for ci, (cvs, cb) in enumerate(comps):
                        if cb + budget.get(ci, 0) > 1:
                            dead = True
                            break
                    if dead:
                        continue
                    if parent_cut is None:
                        res[0] = padd(res[0], pshift(weight, r))
                    else:
                        ci0 = where[parent_cut]
                        st = 1 + comps[ci0][1] + budget.get(ci0, 0)   # 1 + budget, budget in {0,1}
                        res[st] = padd(res[st], pshift(weight, r))
        memo[key] = res
        return res

    out = solve(0, None)
    return padd(padd(out[0], out[1]), out[2])


def zpf_dp(G):
    total = [1]
    for comp_nodes in nx.connected_components(G):
        total = pmul(total, _zpf_connected(G.subgraph(comp_nodes).copy()))
    return total


def main():
    tests = [("K3", [(0, 1), (1, 2), (2, 0)]),
             ("C4", [(0, 1), (1, 2), (2, 3), (3, 0)]),
             ("K4", list(itertools.combinations(range(4), 2))),
             ("2K3", [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)]),
             ("bowtie", [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 2)]),
             ("tri-path-tri", [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 3)]),
             ("tree5", [(0, 1), (1, 2), (2, 3), (3, 4)]),
             ("fan3", [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0), (0, 5), (5, 6), (6, 0)]),
             ("K4+tail", list(itertools.combinations(range(4), 2)) + [(3, 4)]),
             ("theta", [(0, 1), (1, 2), (2, 0), (0, 3), (3, 1)])]
    rng = random.Random(2024)
    for i in range(8):
        n = rng.randint(4, 6)
        m = rng.randint(4, 8)
        E = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            E.append((u, v))
        tests.append(("rand%d" % i, E))

    bad = 0
    rec = []
    for (name, E) in tests:
        G = nx.Graph()
        G.add_edges_from(E)
        nodes = sorted(G.nodes())
        mp = {v: i for i, v in enumerate(nodes)}
        E2 = [(mp[u], mp[v]) for (u, v) in G.edges()]
        brute = Zpf_brute(len(nodes), E2)
        dp = zpf_dp(G)
        ok = (brute == dp)
        bad += (not ok)
        print("%-12s V=%d E=%d  brute=%s\n             dp   =%s   %s"
              % (name, len(nodes), len(E2), brute, dp, "MATCH" if ok else "MISMATCH"), flush=True)
        rec.append(dict(name=name, V=len(nodes), E=len(E2), ok=ok, brute=brute, dp=dp))
    print("\nmatches %d / %d" % (len(tests) - bad, len(tests)))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1724b_block_dp.json'), 'w', encoding='utf-8') as fh:
        json.dump(rec, fh, indent=2)


if __name__ == '__main__':
    main()

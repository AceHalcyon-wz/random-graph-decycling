# -*- coding: utf-8 -*-
"""R1724-A: does the pseudoforest polynomial factor over 2-connected blocks?

Motivated by the tensor-network / boundary-state method (Anthropic ETH artifact):
a renormalisation recursion needs a *constant-size boundary description*.  For
edge subsets the natural boundary is the block tree, and one asks whether

    Zpf(G)  =  prod_i Zf(B_i)  +  sum_i Zu(B_i) * prod_{j != i} Zf(B_j)      (*)

holds, where B_1..B_k are the 2-connected blocks (bridges count as blocks) and
  Zf  = sum over forest subsets of t^|A|,
  Zu  = sum over subsets with total cyclomatic number exactly 1,
  Zpf = sum over pseudoforest subsets (every component has at most one cycle).
(*) is the naive form; it ignores that two cyclic blocks joined at a cut vertex
lie in the SAME component.  We test it and report the smallest counterexample.
"""
from __future__ import annotations

import itertools
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import networkx as nx

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def pmul(a, b):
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


def classify(n, edges, mask):
    """return (n_edges, total_cyclomatic, max_cycles_per_component, is_forest) or None."""
    m = len(edges)
    par = list(range(n))
    cyc = [0] * n

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    k = 0
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            k += 1
            a, b = find(u), find(v)
            if a == b:
                cyc[a] += 1          # one extra cycle in this component
            else:
                par[a] = b
                cyc[b] += cyc[a]
    roots = {find(v) for v in range(n)}
    tot = sum(cyc[r] for r in roots)
    mx = max((cyc[r] for r in roots), default=0)
    return k, tot, mx


def polys(n, edges):
    Zf = [0] * (len(edges) + 1)
    Zu = [0] * (len(edges) + 1)
    Zpf = [0] * (len(edges) + 1)
    for mask in range(1 << len(edges)):
        k, tot, mx = classify(n, edges, mask)
        if mx <= 1:
            Zpf[k] += 1
        if tot == 0:
            Zf[k] += 1
        if tot == 1:
            Zu[k] += 1
    def trim(p):
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        return p
    return trim(Zf), trim(Zu), trim(Zpf)


def block_edges(G):
    """edge lists of the 2-connected blocks of G (bridges are blocks)."""
    out = []
    for b in nx.biconnected_components(G):
        H = G.subgraph(b)
        out.append(list(H.edges()))
    return out


def test(G, name):
    nodes = sorted(G.nodes())
    idx = {v: i for i, v in enumerate(nodes)}
    edges = [(idx[u], idx[v]) for (u, v) in G.edges()]
    n = len(nodes)
    Zf, Zu, Zpf = polys(n, edges)
    blocks = block_edges(G)
    # product of forest polys over blocks, and the one-cyclic-block sums
    prod_all = [1]
    terms = []
    for be in blocks:
        # relabel block's vertices into its own index set
        vs = sorted({x for e in be for x in e})
        mp = {v: i for i, v in enumerate(vs)}
        e2 = [(mp[u], mp[v]) for (u, v) in be]
        bf, bu, _ = polys(len(vs), e2)
        terms.append((bf, bu))
    for bf, bu in terms:
        prod_all = pmul(prod_all, bf)
    one_cyc = [0]
    for i, (bf, bu) in enumerate(terms):
        t = bu
        for j, (bf2, bu2) in enumerate(terms):
            if j != i:
                t = pmul(t, bf2)
        one_cyc = padd(one_cyc, t)
    naive = padd(prod_all, one_cyc)
    ok = (naive == Zpf)
    print("%-14s V=%d E=%d blocks=%d  Zf=%s Zu=%s Zpf=%s  naive=%s  %s"
          % (name, n, len(edges), len(blocks), Zf, Zu, Zpf, naive,
             "MATCH" if ok else "MISMATCH"), flush=True)
    return ok, dict(name=name, V=n, E=len(edges), blocks=len(blocks),
                    Zf=Zf, Zu=Zu, Zpf=Zpf, naive=naive)


def main():
    rec = []
    # single blocks
    for (name, E) in [("K3", [(0, 1), (1, 2), (2, 0)]),
                      ("C4", [(0, 1), (1, 2), (2, 3), (3, 0)]),
                      ("K4", list(itertools.combinations(range(4), 2)))]:
        G = nx.Graph()
        G.add_edges_from(E)
        rec.append(test(G, name))
    # two blocks sharing a cut vertex
    for (name, E) in [("bowtie", [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 2)]),
                      ("tri+tri+path", [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 3)]),
                      ("tri+square", [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 2)]),
                      ("2K3-disjoint", [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)]),
                      ("K4+tail", list(itertools.combinations(range(4), 2)) + [(3, 4)]),
                      ("theta", [(0, 1), (1, 2), (2, 0), (0, 3), (3, 1)])]:
        G = nx.Graph()
        G.add_edges_from(E)
        rec.append(test(G, name))
    n_ok = sum(1 for ok, _ in rec if ok)
    print("\nmatches %d / %d" % (n_ok, len(rec)))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1724a_block_pf.json'), 'w', encoding='utf-8') as fh:
        json.dump([r for _, r in rec], fh, indent=2)


if __name__ == '__main__':
    main()

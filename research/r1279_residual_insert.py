"""
R1279. Does the INSERTION recursion close the hard branches?

For a two-terminal network N (terminals a,b, distinguished edge e):
  X(N,e) = -Delta_{G'}(ab, e)   with G' = N + edge ab            [R1269]
and Delta factors over a 2-cut separating ab from e                [R1262(a)],
with only the branches beta_ab, beta_e mattering                   [R1273].
So X(N,e) <= 0 is provable if X(beta_ab, ab) <= 0 and X(beta_e, e) <= 0,
recursively.  This script collects the hard branches (as in R1278) and tests how
many become provable at recursion depth 1, 2, 3.  ASCII only (D-79).
"""
import sys
import itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1258_valid_vertex import graph_source
from research.r1277_coverage_v3 import coeff_le0, is_k4_family
from research.r1269_equiv import is_sp2
from research.r1273c_coverage_ext import is_bridge, cv_separated
from research.r1278_residual import canon


def provable(edges, a, b, ie, depth, n):
    E = [tuple(sorted(e)) for e in edges]
    if coeff_le0(n, E, a, b, ie):
        return True
    if is_sp2(E, a, b):
        return True
    if is_bridge(E, E[ie]):
        return True
    if cv_separated(n, E, a, b, E[ie]):
        return True
    if is_k4_family(frozenset(E), a, b):
        return True
    if depth <= 0:
        return False
    ab = tuple(sorted((a, b)))
    Gp = list(E)
    if ab not in Gp:
        Gp = Gp + [ab]
    verts = sorted(set([x for e in Gp for x in e]))
    g = nx.Graph()
    g.add_nodes_from(verts)
    g.add_edges_from(Gp)
    for (p, q) in itertools.combinations(verts, 2):
        H = g.copy()
        H.remove_nodes_from([p, q])
        br = []
        for comp in nx.connected_components(H):
            vs = set(comp) | {p, q}
            br.append([tuple(sorted((x, y))) for (x, y) in Gp if x in vs and y in vs])
        idx = {}
        for k, es in enumerate(br):
            for gg in es:
                idx[gg] = k
        if ab not in idx or E[ie] not in idx or idx[ab] == idx[E[ie]]:
            continue
        be = br[idx[E[ie]]]
        bt = br[idx[ab]]
        if provable(bt, p, q, bt.index(ab), depth - 1, n) and \
                provable(be, p, q, be.index(E[ie]), depth - 1, n):
            return True
    return False


def main():
    MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    hard = {}
    for n, edges in graph_source("atlas"):
        if len(edges) > MMAX:
            continue
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(edges)
        if not nx.is_biconnected(G):
            continue
        deg = dict(G.degree())
        deg2 = [w for w in range(n) if deg[w] == 2]
        for e, f in itertools.combinations(sorted(edges), 2):
            if any(w not in e and w not in f for w in deg2):
                continue
            closed = False
            bad = []
            for (u, v) in itertools.combinations(range(n), 2):
                H = G.copy()
                H.remove_nodes_from([u, v])
                br = []
                for comp in nx.connected_components(H):
                    vs = set(comp) | {u, v}
                    br.append(frozenset(tuple(sorted((x, y))) for (x, y) in G.edges()
                                        if x in vs and y in vs))
                if G.has_edge(u, v):
                    br.append(frozenset([tuple(sorted((u, v)))]))
                if len(br) < 2:
                    continue
                idx = {}
                for k, es in enumerate(br):
                    for g in es:
                        idx[g] = k
                if e not in idx or f not in idx or idx[e] == idx[f]:
                    continue
                if provable(list(br[idx[e]]), u, v, list(br[idx[e]]).index(e), 0, n) and \
                        provable(list(br[idx[f]]), u, v, list(br[idx[f]]).index(f), 0, n):
                    closed = True
                    break
                bad.append((u, v, list(br[idx[e]]), list(br[idx[f]])))
            if not closed:
                for (u, v, be, bf) in bad:
                    for (bs, g) in ((be, e), (bf, f)):
                        c = canon(bs, u, v)
                        hard.setdefault(c, (bs, u, v, g))
    print("hard branches: %d" % len(hard), flush=True)
    for D in (1, 2, 3, 4):
        ok = 0
        for c, (bs, u, v, g) in hard.items():
            nu = max([u, v, g[0], g[1]] + [x for e in bs for x in e]) + 1
            if provable(bs, u, v, bs.index(g), D, nu):
                ok += 1
        print("  closed at depth %d : %d / %d" % (D, ok, len(hard)), flush=True)


if __name__ == "__main__":
    main()

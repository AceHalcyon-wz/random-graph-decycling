"""
R1273c. Coverage gain from the R1272 structural lemmas (bridge / cut-vertex).

Closure predicate for a two-terminal network M=(V,E,terminals a,b) with a
distinguished edge g:
    X(M,g) <= 0 provably if
      (SP)   M is two-terminal SP                       [R1265]
      (BR)   g is a bridge of M                          [R1272]
      (CV)   some cut vertex v has g's endpoints in a component of M-v that
             contains neither a nor b                    [R1272]
Kahn at (e,f) in G is closed iff pred(G-e, endpoints(e), f) or
pred(G-f, endpoints(f), e).  ASCII only (D-79).
"""
import sys
import itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1258_valid_vertex import graph_source
from research.r1269_equiv import is_sp2


def is_bridge(edges, g):
    G = nx.Graph()
    verts = set()
    for (u, v) in edges:
        verts.add(u)
        verts.add(v)
    verts.add(g[0])
    verts.add(g[1])
    G.add_nodes_from(verts)
    G.add_edges_from([e for e in edges if e != g])
    return not nx.has_path(G, g[0], g[1])


def cv_separated(n, edges, a, b, g):
    for v in range(n):
        H = nx.Graph()
        H.add_nodes_from(range(n))
        H.add_edges_from(edges)
        H.remove_node(v)
        comps = list(nx.connected_components(H))
        for C in comps:
            if (a in C) or (b in C):
                continue
            if g[0] in C and g[1] in C:
                return True
    return False


def pred(n, edges, a, b, g):
    if is_sp2(edges, a, b):
        return True
    if is_bridge(edges, g):
        return True
    if cv_separated(n, edges, a, b, g):
        return True
    return False


def main():
    MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    tab = Counter()
    for n, edges in graph_source("atlas"):
        if len(edges) > MMAX:
            continue
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(edges)
        if not nx.is_biconnected(G):
            continue
        deg = dict(G.degree())
        deg2 = [v for v in range(n) if deg[v] == 2]
        for e, f in itertools.combinations(sorted(edges), 2):
            stuck = not any(v not in e and v not in f for v in deg2)
            key = "stuck" if stuck else "free"
            tab[key] += 1
            E1 = [g for g in edges if g != e]
            cl = pred(n, E1, e[0], e[1], f)
            if not cl:
                E2 = [g for g in edges if g != f]
                cl = pred(n, E2, f[0], f[1], e)
            if cl:
                tab[key + "_closed"] += 1
    print("2-connected graphs n<=7, m<=%d  (closure via R1265 + R1272)" % MMAX,
          flush=True)
    for k in ("free", "stuck"):
        print("  %-5s pairs=%d   closed=%d" % (k, tab[k], tab[k + "_closed"]),
              flush=True)


if __name__ == "__main__":
    main()

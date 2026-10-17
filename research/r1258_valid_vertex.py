"""
R1258. Gap (i) of the SP induction (R1256c): for which SP graphs / edge pairs does
NO degree-2 vertex avoid the endpoints of e,f?

The S-step (R1254/R1256) needs a degree-2 vertex v with v NOT in e and v NOT in f
(then R+h = G/av is SP and the induction closes).  Here we check, exhaustively on
2-connected SP graphs (atlas n in [4,7], m<=MMAX; and n=8, m<=MMAX), for every
edge pair (e,f), whether such a v exists; we list the "no valid vertex" cases and
group them by graph so the residual base-case family is explicit.
ASCII only (D-79).
"""
import sys, itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1252_atlas_sp import is_sp


def is_sp_graph(G):
    for comp in nx.biconnected_components(G):
        H = G.subgraph(comp)
        edges = [tuple(sorted(e)) for e in H.edges()]
        if len(edges) <= 1:
            continue
        if not is_sp(len(comp), edges):
            return False
    return True


def graph_source(mode):
    if mode == "8":
        from research.r1254_eight_vertex import enumerate_connected_8
        uniq, _ = enumerate_connected_8()
        for edges in uniq:
            yield 8, list(edges)
    else:
        for G in nx.graph_atlas_g():
            n = G.number_of_nodes()
            if n < 4 or n > 7 or not nx.is_connected(G):
                continue
            yield n, [tuple(sorted(e)) for e in G.edges()]


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "atlas"
    MMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    tot_pairs = 0
    ok_pairs = 0
    bad = []
    for n, edges in graph_source(mode):
        if len(edges) > MMAX:
            continue
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(edges)
        if not nx.is_biconnected(G):
            continue
        if not is_sp_graph(G):
            continue
        adj = {w: [] for w in range(n)}
        for (a, b) in edges:
            adj[a].append(b); adj[b].append(a)
        deg2 = [w for w in range(n) if len(adj[w]) == 2]
        for e, f in itertools.combinations(edges, 2):
            tot_pairs += 1
            if any(v not in e and v not in f for v in deg2):
                ok_pairs += 1
            else:
                bad.append((n, tuple(edges), e, f, tuple(sorted(deg2))))
    print("mode=%s m<=%d : 2-connected SP pairs=%d ; WITH a valid degree-2 vertex=%d"
          % (mode, MMAX, tot_pairs, ok_pairs), flush=True)
    print("no-valid-vertex pairs = %d" % len(bad), flush=True)
    c = Counter((n, edges) for (n, edges, e, f, d) in bad)
    print("distinct SP graphs responsible: %d" % len(c), flush=True)
    shown = 0
    for (n, edges), k in c.most_common():
        deg = {}
        for (a, b) in edges:
            deg[a] = deg.get(a, 0) + 1
            deg[b] = deg.get(b, 0) + 1
        d2 = tuple(sorted(v for v in deg if deg[v] == 2))
        ex = [ (e, f) for (nn, ee, e, f, dd) in bad if ee == edges ][:3]
        print("   n=%d m=%d deg2=%s  pairs=%d  ex=%s  edges=%s"
              % (n, len(edges), d2, k, ex, list(edges)), flush=True)
        shown += 1
        if shown >= 15:
            break


if __name__ == "__main__":
    main()

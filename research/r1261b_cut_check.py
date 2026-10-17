"""
R1261b. Applicability of the P-step to the "stuck family" (R1260(b)).

For every 2-connected SP graph (atlas n in [4,7], m<=MMAX) and every edge pair
(e,f) whose elementary reduction is stuck, check whether there is a 2-vertex cut
{a,b} such that some bridge of G-{a,b} contains BOTH e and f (so that G = N1 || N2
with e,f in E(N1) and the R1257 P-step identity applies to the pair).
ASCII only (D-79).
"""
import sys, itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1258_valid_vertex import is_sp_graph, graph_source


def bridges_of(G, a, b):
    """Edge sets of the components of G - {a,b} (as edge lists)."""
    H = G.copy()
    H.remove_nodes_from([a, b])
    out = []
    for comp in nx.connected_components(H):
        es = []
        for (u, v) in G.edges():
            if (u in comp and v in comp) or (u in comp and v in (a, b)) \
               or (v in comp and u in (a, b)) or (u in (a, b) and v in (a, b)):
                es.append(tuple(sorted((u, v))))
        out.append(frozenset(es))
    return out


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "atlas"
    MMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    tab = Counter()
    for n, edges in graph_source(mode):
        if len(edges) > MMAX:
            continue
        G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
        if not nx.is_biconnected(G) or not is_sp_graph(G):
            continue
        deg2 = [v for v in range(n) if G.degree(v) == 2]
        for e, f in itertools.combinations(edges, 2):
            # stuck?
            if any(v not in e and v not in f for v in deg2):
                continue  # not stuck: elementary step available
            ok = False
            sides = []
            for (a, b) in itertools.combinations(range(n), 2):
                if G.has_edge(a, b) and False:
                    pass
                bs = bridges_of(G, a, b)
                if len(bs) < 2:
                    continue
                for B in bs:
                    if e in B and f in B and len(B) < len(edges):
                        ok = True
                        sides.append(len(B))
            tab["stuck"] += 1
            if ok:
                tab["has_cut_same_side"] += 1
                tab["min_side_lt_m"] += 1
            else:
                tab["no_such_cut"] += 1
    print("mode=%s m<=%d" % (mode, MMAX))
    print("  stuck pairs                        : %d" % tab["stuck"])
    print("  with 2-cut putting e,f on one side : %d" % tab["has_cut_same_side"])
    print("  without such a 2-cut               : %d" % tab["no_such_cut"])


if __name__ == "__main__":
    main()

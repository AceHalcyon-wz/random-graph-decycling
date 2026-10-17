"""
R1256c. Exhaustive test of the sharp sub-lemma:
    "SP  =>  the cross term B of the degree-2 suppression is coefficientwise >= 0"

For every graph of the atlas with n in [4,7] and m <= MMAX:
  * classify SP = K4-minor-free via block-wise series/parallel reduction
    (a graph is SP iff every 2-connected block is SP; D-118),
  * for every degree-2 vertex v (with at least two other edges) and every pair
    e,f of edges NOT incident to v, compute the h-slices (D0,B,D1) of
    Delta_{R+h}(e,f) (R1254b) and record the sign of B's smallest coefficient.
Report, separately for SP and non-SP graphs, how many (graph,v,e,f) cases have
B<0.  This is the exact hypothesis needed to make the S-step of the SP induction
(R1254(b)(c)(i)) valid on the SP class.
ASCII only (D-79).
"""
import sys, itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1252_atlas_sp import is_sp
from research.r1256_slice_check import slices_for, minsign

MMAX = 10


def is_sp_graph(G):
    """SP iff every biconnected block is series-parallel."""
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
    tab = Counter()
    viol = []
    tested = 0
    for n, edges in graph_source(mode):
        m = len(edges)
        if m > MMAX:
            continue
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(edges)
        sp = is_sp_graph(G)
        adj = {w: [] for w in range(n)}
        for (a, b) in edges:
            adj[a].append(b); adj[b].append(a)
        deg2 = [w for w in range(n) if len(adj[w]) == 2]
        for v in deg2:
            inc = [g for g in edges if v in g]
            if len(inc) != 2:
                continue
            R = [g for g in edges if g not in inc]
            if len(R) < 2:
                continue
            for e, f in itertools.combinations(R, 2):
                r = slices_for(n, edges, v, e, f)
                if r is None:
                    continue
                tested += 1
                _, B, _ = r
                mB = minsign(B)
                neg = (mB is not None and mB < 0)
                tab[(sp, neg)] += 1
                if neg and len(viol) < 15:
                    viol.append((n, edges, v, e, f, mB))
    print("=" * 64)
    print("mode=%s  cases=%d : contingency (is_SP, B_has_negative_coeff)"
          % (mode, tested))
    for k in sorted(tab):
        print("   SP=%-5s B<0=%-5s : %d" % (k[0], k[1], tab[k]))
    print("SP cases with B<0 (would FALSIFY the sub-lemma): %d" % tab[(True, True)])
    print("non-SP cases with B>=0 : %d" % tab[(False, False)])
    for (n, edges, v, e, f, mB) in viol:
        print("   B<0 example: n=%d v=%d e=%s f=%s minB=%s" % (n, v, e, f, mB))



if __name__ == "__main__":
    main()

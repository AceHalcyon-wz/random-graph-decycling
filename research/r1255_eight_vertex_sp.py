"""
R1255. n = 8 extension of the SP dichotomy (extends R1252).

R1252 established, exhaustively on 2-connected atlas graphs with n <= 7 and
m <= 10, that  Delta_ef(w) per-monomial nonnegative  <=>  SP (K4-minor-free).
Here we push the exhaustive side to n = 8 (2-connected, m <= 10), using the
8-vertex connected-graph enumeration of R1254.

SP test: standard series/parallel reduction (suppress a degree-2 vertex, merge
parallel edges) -- valid as a K4-minor-free test ONLY on 2-connected graphs
(D-118), hence the 2-connected restriction.

Multivariate Delta: research/r1250_multivar_delta.check (DFS over acyclic edge
subsets with a NO-path-compression rollback union-find; D-117).
ASCII only (D-79).
"""
import sys, itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1254_eight_vertex import enumerate_connected_8
from research.r1252_atlas_sp import is_sp
import research.r1250_multivar_delta as M

MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10


def two_connected(n, edges):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(edges)
    return nx.is_biconnected(G)


def main():
    uniq, cand = enumerate_connected_8()
    print("connected 8-vertex graphs: %d" % len(uniq), flush=True)
    tab = Counter()
    checked = []
    for edges in uniq:
        n = 8
        m = len(edges)
        if m > MMAX:
            continue
        if not two_connected(n, edges):
            continue
        sp = is_sp(n, edges)
        npairs = 0
        negtot = 0
        for ie, jf in itertools.combinations(range(m), 2):
            _, nd, nneg, D = M.check(n, edges, ie, jf)
            npairs += 1
            negtot += nneg
        if npairs == 0:
            continue
        hasneg = negtot > 0
        tab[(sp, hasneg)] += 1
        checked.append((edges, sp, npairs, negtot))
    tot = sum(tab.values())
    print("=" * 60)
    print("n=8, 2-connected, m<=%d : graphs tested = %d" % (MMAX, tot))
    print("contingency (is_SP, has_negative_monomial) -> #graphs")
    for k in sorted(tab):
        print("   SP=%-5s hasNeg=%-5s : %d" % (k[0], k[1], tab[k]))
    mixed = tab[(True, True)] + tab[(False, False)]
    print("MIXED cells total = %d  (0 => exhaustive 2-sided dichotomy at n=8)"
          % mixed)
    for (edges, sp, npairs, negtot) in checked:
        if sp and negtot > 0:
            print("   COUNTEREXAMPLE (SP but negative): %s neg=%d" % (edges, negtot))
    for (edges, sp, npairs, negtot) in checked:
        if (not sp) and negtot == 0:
            print("   OTHER SIDE (non-SP but zero neg): %s" % (edges,))


if __name__ == "__main__":
    main()

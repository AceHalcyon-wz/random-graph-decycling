"""
R1252. Exhaustive test of the SP dichotomy on the graph atlas (n<=7):
   Delta_ef per-monomial nonnegative  <=>  graph is series-parallel (K4-minor-free)?
Method: iterate nx.graph_atlas_g(); keep connected graphs with m <= MMAX;
classify SP by the standard series/parallel reduction (suppress degree-2 vertices;
merge parallel edges; SP iff reduces to a single edge).
For every non-parallel pair (e,f): multivariate Delta via r1250_multivar_delta.check,
count negative monomials. Report a 2x2 contingency table (SP?, has-negative?).
ASCII only (D-79).
"""
import sys, itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
import research.r1250_multivar_delta as M

MMAX = 11


def is_sp(n, edges):
    """Standard SP reduction on a multigraph (edge list with possible repeats)."""
    edges = [tuple(sorted(e)) for e in edges]
    while True:
        # parallel reduction
        cnt = Counter(edges)
        if any(v > 1 for v in cnt.values()):
            edges = sorted(set(edges))
            if len(edges) == 1:
                return True
            continue
        # find a degree-2 vertex
        deg = Counter()
        adj = {}
        for (a, b) in edges:
            deg[a] += 1; deg[b] += 1
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
        deg2 = [v for v in deg if deg[v] == 2]
        if not deg2:
            return len(edges) == 1
        v = deg2[0]
        a, b = adj[v]
        # remove the two incident edges, add (a,b)
        e1 = tuple(sorted((v, a))); e2 = tuple(sorted((v, b)))
        rem = list(edges)
        rem.remove(e1); rem.remove(e2)
        rem.append(tuple(sorted((a, b))))
        edges = rem


def main():
    tab = Counter()
    checked = []
    for g in nx.graph_atlas_g():
        n = g.number_of_nodes()
        if n < 3 or n > 7 or not nx.is_connected(g):
            continue
        edges = [tuple(sorted(e)) for e in g.edges()]
        if len(edges) > MMAX:
            continue
        sp = is_sp(n, edges)
        npairs = 0; negtot = 0
        for ie, if_ in itertools.combinations(range(len(edges)), 2):
            if edges[ie] == edges[if_]:
                continue
            _, nd, nneg, D = M.check(n, edges, ie, if_)
            npairs += 1; negtot += nneg
        if npairs == 0:
            continue
        hasneg = negtot > 0
        tab[(sp, hasneg)] += 1
        checked.append((n, edges, sp, npairs, negtot))
    print("atlas n<=7, m<=%d, connected: graphs tested = %d" % (MMAX, sum(tab.values())))
    print("contingency  (is_SP, has_negative_monomial) -> #graphs")
    for k in sorted(tab):
        print("   SP=%-5s hasNeg=%-5s : %d" % (k[0], k[1], tab[k]))
    print()
    print("graphs that are SP but SHOW a negative monomial (counterexamples to the dichotomy):")
    for (n, edges, sp, npairs, negtot) in checked:
        if sp and negtot > 0:
            print("   n=%d edges=%s neg=%d" % (n, edges, negtot))
    print("graphs that are NON-SP but show NO negative monomial (other side):")
    c = 0
    for (n, edges, sp, npairs, negtot) in checked:
        if (not sp) and negtot == 0:
            c += 1
            if c <= 12:
                print("   n=%d m=%d edges=%s" % (n, len(edges), edges))
    print("   total non-SP with zero negatives:", c)


if __name__ == "__main__":
    main()

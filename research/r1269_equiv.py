"""
R1269. Equivalent one-edge form of Kahn, and its R1265 coverage.

Take the trivial 2-cut decomposition G = {e} || (G-e) at the endpoints a,b of e.
R1262(a) then gives, for every edge f != e,

    Delta_G(e,f) = X({e}, e) * X(G-e, f) = (-1) * X(G-e, f).

Hence Kahn's conjecture (Delta_G(e,f) >= 0 for all G,e,f) is EXACTLY equivalent to
the universal one-edge inequality  X(N,g) <= 0  over all two-terminal networks N
and all edges g.  R1265 proves the SP case, so every pair (e,f) with G-e (or G-f)
a two-terminal SP network is closed unconditionally.

This script (1) verifies Delta = -X exactly on random graphs, (2) counts, over all
2-connected graphs n<=7 m<=10, how many pairs are closed this way, using a proper
two-terminal SP reduction (terminals never suppressed).  ASCII only (D-79).
"""
import sys
import itertools
import random
from fractions import Fraction
from collections import Counter
sys.path.insert(0, '.')
from research.r1254b_series_identity import delta_num
from research.r1265_one_edge_sp import X_of_graph
import networkx as nx
from research.r1258_valid_vertex import graph_source


def is_sp2(edges, a, b):
    """Two-terminal SP test: reduce parallel edges and suppress degree-2 vertices
    other than the terminals a,b; SP iff the result is the single edge (a,b)."""
    E = [tuple(sorted(e)) for e in edges]
    for _ in range(10000):
        cnt = Counter(E)
        if any(v > 1 for v in cnt.values()):
            E = sorted(set(E))
            continue
        if len(E) == 1:
            return E[0] == tuple(sorted((a, b)))
        if len(E) == 0:
            return a == b
        deg = Counter()
        adj = {}
        for (u, v) in E:
            deg[u] += 1
            deg[v] += 1
            adj.setdefault(u, set()).add(v)
            adj.setdefault(v, set()).add(u)
        supp = [v for v in deg if deg[v] == 2 and v not in (a, b)]
        if not supp:
            return False
        v = supp[0]
        u, w = sorted(adj[v])
        E = [e for e in E if v not in e]
        E.append(tuple(sorted((u, w))))
    return False


def verify_equiv():
    rng = random.Random(20261027)
    tot = bad = 0
    trials = 0
    while tot < 400 and trials < 20000:
        trials += 1
        n = rng.randint(4, 8)
        es = set()
        for u in range(n):
            for v in range(u + 1, n):
                if rng.random() < 0.45:
                    es.add((u, v))
        edges = sorted(es)
        m = len(edges)
        if m < 3 or m > 11:
            continue
        if not all(x in [y for e in edges for y in e] for x in range(n)):
            pass
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(edges)
        if not nx.is_connected(G):
            continue
        e, f = rng.sample(edges, 2)
        wlist = [Fraction(rng.randint(1, 9), rng.randint(1, 5)) for _ in edges]
        ie = edges.index(e)
        jf = edges.index(f)
        D = delta_num(n, edges, wlist, ie, jf)
        rem = [i for i in range(m) if i != ie]
        e1 = [edges[i] for i in rem]
        w1 = [wlist[i] for i in rem]
        jf1 = rem.index(jf)
        a, b = e
        Xv = X_of_graph(n, e1, w1, a, b, jf1)
        tot += 1
        if D != -Xv:
            bad += 1
            if bad <= 5:
                print("  MISMATCH n=%d e=%s f=%s D=%s -X=%s" % (n, e, f, D, -Xv),
                      flush=True)
    print("equivalence Delta = -X : failures %d / %d" % (bad, tot), flush=True)


def coverage():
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
            # close via e: G-e SP as two-terminal network with terminals endpoints(e)
            e1 = [g for g in edges if g != e]
            close = is_sp2(e1, e[0], e[1])
            if not close:
                f1 = [g for g in edges if g != f]
                close = is_sp2(f1, f[0], f[1])
            if close:
                tab[key + "_closed"] += 1
    print("2-connected graphs n<=7, m<=%d  (closure via R1269+ R1265)" % MMAX,
          flush=True)
    for k in ("free", "stuck"):
        print("  %-5s pairs=%d   closed by R1269+R1265=%d"
              % (k, tab[k], tab[k + "_closed"]), flush=True)


def main():
    verify_equiv()
    coverage()


if __name__ == "__main__":
    main()

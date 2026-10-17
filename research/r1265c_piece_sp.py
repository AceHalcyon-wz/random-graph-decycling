"""
R1265c. Coverage of the R1265 SP-theorem on the 2-cut reduction, over ALL
2-connected graphs n<=7, m<=10 (NOT restricted to SP).

For a 2-vertex cut {a,b} of G the branches are the components of G - {a,b},
each turned into a two-terminal network with terminals a,b, plus the edge ab
itself when present.  G splits as the PARALLEL composition of its branches.

R1262(a) gives  Delta_G(e,f) = X(N1,e) X(N2,f)  whenever a 2-cut separates e,f,
and R1265 proves X < 0 for every two-terminal SP network.  Hence:

    if a 2-cut separates e,f and EVERY branch is SP,  then  Delta_G(e,f) > 0
    unconditionally (value level).

This script counts, for all edge pairs, whether such a separating SP 2-cut
exists; it also restricts to the "stuck" pairs (no degree-2 vertex outside e,f,
where the elementary S-step is unavailable).  ASCII only (D-79).
"""
import sys
import itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1252_atlas_sp import is_sp
from research.r1258_valid_vertex import graph_source


def branches(G, a, b):
    H = G.copy()
    H.remove_nodes_from([a, b])
    out = []
    for comp in nx.connected_components(H):
        vs = set(comp) | {a, b}
        es = frozenset(tuple(sorted((u, v))) for (u, v) in G.edges()
                       if u in vs and v in vs)
        out.append((vs, es))
    if G.has_edge(a, b):
        out.append(({a, b}, frozenset([tuple(sorted((a, b)))])))
    return out


def all_branches_sp(br):
    for vs, es in br:
        if not is_sp(len(vs), [tuple(sorted(e)) for e in es]):
            return False
    return True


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
            tab["stuck" if stuck else "free"] += 1
            sep = False
            sep_sp = False
            for (a, b) in itertools.combinations(range(n), 2):
                br = branches(G, a, b)
                if len(br) < 2:
                    continue
                idx = {}
                for k, (vs, es) in enumerate(br):
                    for g in es:
                        idx[g] = k
                if e in idx and f in idx and idx[e] != idx[f]:
                    sep = True
                    if all_branches_sp(br):
                        sep_sp = True
                        break
            key = ("stuck" if stuck else "free")
            tab[key + "_sep"] += 1 if sep else 0
            tab[key + "_sep_sp"] += 1 if sep_sp else 0
            if not sep:
                tab[key + "_noscut"] += 1
    print("2-connected graphs, n<=7, m<=%d" % MMAX, flush=True)
    for k in ("free", "stuck"):
        print("  %-5s pairs=%d   sep 2-cut=%d   sep 2-cut with ALL branches SP=%d"
              % (k, tab[k], tab[k + "_sep"], tab[k + "_sep_sp"]), flush=True)
    print("  pairs with NO separating 2-cut: free=%d  stuck=%d"
          % (tab.get("free_noscut", 0), tab.get("stuck_noscut", 0)), flush=True)


if __name__ == "__main__":
    main()

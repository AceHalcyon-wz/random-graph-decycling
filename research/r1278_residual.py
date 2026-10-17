"""
R1278. Map the RESIDUAL frontier at n<=7, m<=10.

Collect, over all 2-connected graphs n<=7, m<=10 and all edge pairs (e,f) that
the R1277 certificate set does NOT close, every 2-cut branch that fails to be
provable -- up to isomorphism (canonical relabelling).  These are the genuine
"hard" 2-terminal networks of the reduction.  ASCII only (D-79).
"""
import sys
import itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1258_valid_vertex import graph_source
from research.r1277_coverage_v3 import provable


def canon(edges, p, q):
    verts = sorted(set([x for e in edges for x in e]) | {p, q})
    idx = {v: i for i, v in enumerate(verts)}
    L = len(verts)
    best = None
    for perm in itertools.permutations(range(L)):
        m = {verts[i]: perm[i] for i in range(L)}
        es = tuple(sorted(tuple(sorted((m[x], m[y]))) for (x, y) in edges))
        tp = tuple(sorted((m[p], m[q])))
        key = (es, tp)
        if best is None or key < best:
            best = key
    return best


def main():
    MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    hard = set()
    unclosed = 0
    tot_stuck = 0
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
            tot_stuck += 1
            closed = False
            badbranches = set()
            for (u, v) in itertools.combinations(range(n), 2):
                H = G.copy()
                H.remove_nodes_from([u, v])
                br = []
                for comp in nx.connected_components(H):
                    vs = set(comp) | {u, v}
                    es = frozenset(tuple(sorted((x, y))) for (x, y) in G.edges()
                                   if x in vs and y in vs)
                    br.append(es)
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
                pe = provable(br[idx[e]], e, u, v, n)
                pf = provable(br[idx[f]], f, u, v, n)
                if pe and pf:
                    closed = True
                    break
                if not pe:
                    badbranches.add(canon(list(br[idx[e]]), u, v))
                if not pf:
                    badbranches.add(canon(list(br[idx[f]]), u, v))
            if not closed:
                unclosed += 1
                hard |= badbranches
    print("2-connected n<=7, m<=%d : stuck pairs=%d, UNCLOSED=%d"
          % (MMAX, tot_stuck, unclosed), flush=True)
    print("distinct HARD branches (up to iso): %d" % len(hard), flush=True)
    sizes = Counter(len(es) for (es, tp) in hard)
    print("  by edge count:", dict(sorted(sizes.items())), flush=True)
    for (es, tp) in sorted(hard, key=lambda t: (len(t[0]), t))[:12]:
        print("   m=%d terminals=%s edges=%s" % (len(es), tp, es), flush=True)


if __name__ == "__main__":
    main()

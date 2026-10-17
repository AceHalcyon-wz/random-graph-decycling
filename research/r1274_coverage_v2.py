"""
R1274. Improved unconditional coverage of Kahn's Delta >= 0.

R1262(a): for ANY 2-vertex separation {u,v} with e,f in different branches,
    Delta_G(e,f) = X(N1,e) * X(N2,f),  Ni = the two sides.
By the parallel rule (R1265) the side containing e has
    X(N1,e) = (prod over the OTHER branches of (Z_beta - B_beta)^2) * X(beta_e,e),
so the other branches are IRRELEVANT: sign(Delta) = sign X(beta_e,e)*sign X(beta_f,f).
Hence Kahn at (e,f) is closed whenever SOME 2-cut separates e,f into branches
beta_e, beta_f that are EACH provably <= 0 (SP [R1265] or bridge/cut-vertex
separated [R1272]).  This strictly generalises R1266 (which required ALL branches
SP).  ASCII only (D-79).
"""
import sys
import itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1258_valid_vertex import graph_source
from research.r1269_equiv import is_sp2
from research.r1273c_coverage_ext import is_bridge, cv_separated
from research.r1252_atlas_sp import is_sp


def all_sp2(br, u, v):
    for es in br:
        if not is_sp2([tuple(sorted(e)) for e in es], u, v):
            return False
    return True


def all_sp_graph(br):
    for es in br:
        E = [tuple(sorted(e)) for e in es]
        nv = len(set([x for e in E for x in e])) or 2
        if not is_sp(nv, E):
            return False
    return True


def branches(G, u, v):
    H = G.copy()
    H.remove_nodes_from([u, v])
    out = []
    for comp in nx.connected_components(H):
        vs = set(comp) | {u, v}
        es = frozenset(tuple(sorted((a, b))) for (a, b) in G.edges()
                       if a in vs and b in vs)
        out.append(es)
    if G.has_edge(u, v):
        out.append(frozenset([tuple(sorted((u, v)))]))
    return out


def provable(es, g, u, v, n):
    E = [tuple(sorted(e)) for e in es]
    if is_sp2(E, u, v):
        return True
    if is_bridge(E, g):
        return True
    if cv_separated(n, E, u, v, g):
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
        deg2 = [w for w in range(n) if deg[w] == 2]
        for e, f in itertools.combinations(sorted(edges), 2):
            stuck = not any(w not in e and w not in f for w in deg2)
            key = "stuck" if stuck else "free"
            tab[key] += 1
            clB = clA = clG = False
            for (u, v) in itertools.combinations(range(n), 2):
                br = branches(G, u, v)
                if len(br) < 2:
                    continue
                idx = {}
                for k, es in enumerate(br):
                    for g in es:
                        idx[g] = k
                if e not in idx or f not in idx or idx[e] == idx[f]:
                    continue
                if all_sp_graph(br):
                    clG = True
                if all_sp2(br, u, v):
                    clA = True
                be = list(br[idx[e]])
                bf = list(br[idx[f]])
                if provable(be, e, u, v, n) and provable(bf, f, u, v, n):
                    clB = True
                if clB and clA and clG:
                    break
            if clB:
                tab[key + "_clB"] += 1
            if clA:
                tab[key + "_clA"] += 1
            if clG:
                tab[key + "_clG"] += 1
    print("2-connected n<=7, m<=%d  (branch-level, R1262+R1265+R1272)" % MMAX,
          flush=True)
    for k in ("free", "stuck"):
        print("  %-5s pairs=%d  clB(branch provable)=%d  clA(all-2termSP)=%d  "
              "clG(all graph-SP)=%d"
              % (k, tab[k], tab[k + "_clB"], tab[k + "_clA"], tab[k + "_clG"]),
              flush=True)


if __name__ == "__main__":
    main()

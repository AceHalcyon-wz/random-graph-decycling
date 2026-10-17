"""
R1277. Best-so-far UNCONDITIONAL coverage of Kahn, using every proved certificate.

Per-branch "provable X <= 0" predicates combined:
  (SP)   two-terminal SP                              [R1265]
  (BR)   e is a bridge                                [R1272]
  (CV)   e separated from the terminals by a cut vertex[R1272]
  (CF)   -X has all nonnegative coefficients (all-weights proof) [R1275]
and by the branch-level criterion sign(Delta)=sign X(beta_e)*sign X(beta_f)
[R1273] only the two branches containing e,f matter.  ASCII only (D-79).
"""
import sys
import itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1258_valid_vertex import graph_source
from research.r1269_equiv import is_sp2
from research.r1273c_coverage_ext import is_bridge, cv_separated
from research.r1276_coeffwise import poly_zb, pmul, psub


def coeff_le0(n, E, u, v, ie):
    Z, B = poly_zb(n, E, u, v, ie)
    X = psub(pmul(Z[1], B[0]), pmul(Z[0], B[1]))
    if not X:
        return True
    return all(c <= 0 for c in X.values())


def is_k4_family(es, u, v):
    """The branch is exactly K4 (4 vertices, all 6 edges) -> X<=0 provable for
    EVERY terminal pair and edge (R1274).  Terminals u,v must be in it."""
    E = [tuple(sorted(e)) for e in es]
    verts = sorted(set([x for e in E for x in e]))
    if len(verts) != 4 or len(E) != 6:
        return False
    S = set(E)
    for (i, j) in itertools.combinations(verts, 2):
        if tuple(sorted((i, j))) not in S:
            return False
    return u in verts and v in verts


def provable(es, g, u, v, n):
    E = [tuple(sorted(e)) for e in es]
    if is_sp2(E, u, v):
        return True
    if is_bridge(E, g):
        return True
    if cv_separated(n, E, u, v, g):
        return True
    if is_k4_family(es, u, v):
        return True
    ie = E.index(tuple(sorted(g)))
    return coeff_le0(n, E, u, v, ie)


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
            closed = False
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
                if provable(br[idx[e]], e, u, v, n) and \
                        provable(br[idx[f]], f, u, v, n):
                    closed = True
                    break
            if closed:
                tab[key + "_closed"] += 1
    print("2-connected n<=7, m<=%d  (SP + bridge + cutvertex + coefficientwise)"
          % MMAX, flush=True)
    for k in ("free", "stuck"):
        print("  %-5s pairs=%d   closed=%d" % (k, tab[k], tab[k + "_closed"]),
              flush=True)


if __name__ == "__main__":
    main()

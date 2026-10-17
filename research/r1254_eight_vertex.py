"""
R1254. Exhaustive n = 8 extension.

(1) Enumerate all non-isomorphic CONNECTED simple graphs on 8 vertices.
    Construction: every connected 8-vertex graph G arises from a 7-vertex graph
    H = G - v (v an arbitrary vertex) by adding v with a nonempty neighbourhood
    inside H.  Take every graph of the 7-vertex atlas (all 1253 atlas graphs,
    padded with isolated vertices to exactly 7), add vertex 7 with neighbourhood
    S subset of {0..6}, S != empty, keep the connected results, dedupe by
    (m, Weisfeiler-Lehman hash) buckets + exact isomorphism.
    Sanity: the unique count MUST equal 11117 (known number of connected
    unlabelled graphs on 8 nodes).

(2) For every edge pair (e,f) (simple graph => always independent, D-116)
    compute Delta_ef(t) = Z_{G/e} Z_{G/f} - Z_G Z_{G/ef} exactly with the packed
    big-integer engine and test coefficientwise nonnegativity.  A negative
    coefficient, or (equivalently here) a positive real root, would falsify the
    coefficientwise target of R1248/R1249/R1253.

ASCII only (D-79).  Prints one progress line per 1000 graphs and a final summary.
"""
import sys, time
sys.path.insert(0, '.')
import networkx as nx
from research.r1249_fastpack import z_packed, contract, unpack

N8 = 8
LIMBS = 2 * N8 + 2


def enumerate_connected_8():
    """Return the list of (n, sorted edge tuple) of all connected 8-vertex graphs."""
    atlas = list(nx.graph_atlas_g())
    buckets = {}
    uniq = []
    cand = 0
    for H in atlas:
        nH = H.number_of_nodes()
        if nH > 7:
            continue
        base = [tuple(sorted(e)) for e in H.edges()]
        for S in range(1, 128):
            cand += 1
            edges = base + [(i, 7) for i in range(7) if (S >> i) & 1]
            G = nx.Graph()
            G.add_nodes_from(range(8))
            G.add_edges_from(edges)
            if not nx.is_connected(G):
                continue
            key = (G.number_of_edges(),
                   nx.weisfeiler_lehman_graph_hash(G, iterations=4))
            b = buckets.setdefault(key, [])
            if any(nx.is_isomorphic(G, R) for R in b):
                continue
            b.append(G)
            uniq.append(tuple(sorted(edges)))
    return uniq, cand


def delta_coeffs(n, edges, e, f, ZG=None):
    """Exact integer coefficient list of Delta_ef = Z_{G/e}Z_{G/f} - Z_G Z_{G/ef}."""
    if ZG is None:
        ZG = z_packed(n, edges)
    n1, e1 = contract(n, edges, [e])
    n2, e2 = contract(n, edges, [f])
    n3, e3 = contract(n, edges, [e, f])
    Z1 = z_packed(n1, e1)
    Z2 = z_packed(n2, e2)
    Z3 = z_packed(n3, e3)
    packed = Z1 * Z2 - ZG * Z3
    L = unpack(packed, LIMBS)
    chk = 0
    for i, c in enumerate(L):
        chk |= c << (160 * i)
    assert chk == packed, "LIMB CARRY DETECTED"
    while len(L) > 1 and L[-1] == 0:
        L.pop()
    return L


def check_graph(n, edges):
    ZG = z_packed(n, edges)
    m = len(edges)
    Ze = [z_packed(*contract(n, edges, [edges[i]])) for i in range(m)]
    nneg = 0
    mincoef = None
    zero = 0
    npairs = 0
    for i in range(m):
        for j in range(i + 1, m):
            npairs += 1
            n3, e3 = contract(n, edges, [edges[i], edges[j]])
            Z3 = z_packed(n3, e3)
            packed = Ze[i] * Ze[j] - ZG * Z3
            L = unpack(packed, LIMBS)
            chk = 0
            for k, c in enumerate(L):
                chk |= c << (160 * k)
            assert chk == packed, "LIMB CARRY DETECTED"
            if any(c < 0 for c in L):
                nneg += 1
            nz = any(c != 0 for c in L)
            if not nz:
                zero += 1
            else:
                c = min(c for c in L if c != 0)
                if mincoef is None or c < mincoef:
                    mincoef = c
    return npairs, nneg, zero, mincoef


def main():
    t0 = time.time()
    uniq, cand = enumerate_connected_8()
    print("candidates=%d  unique connected 8-vertex graphs=%d  (expect 11117)"
          % (cand, len(uniq)), flush=True)
    if len(uniq) != 11117:
        print("ENUMERATION MISMATCH", flush=True)
    tot_pairs = 0
    tot_neg = 0
    tot_zero = 0
    gmin = None
    viol = []
    for idx, edges in enumerate(uniq):
        n = 8
        npairs, nneg, zero, mc = check_graph(n, edges)
        tot_pairs += npairs
        tot_neg += nneg
        tot_zero += zero
        if mc is not None and (gmin is None or mc < gmin):
            gmin = mc
        if nneg:
            viol.append((edges, nneg))
        if (idx + 1) % 1000 == 0:
            print("  ...%d/%d graphs, pairs=%d, neg=%d (%.1fs)"
                  % (idx + 1, len(uniq), tot_pairs, tot_neg, time.time() - t0),
                  flush=True)
    print("=" * 60)
    print("n=8 CONNECTED exhaustive: graphs=%d  pairs=%d" % (len(uniq), tot_pairs))
    print("  pairs with a NEGATIVE coefficient : %d" % tot_neg)
    print("  pairs with Delta == 0             : %d" % tot_zero)
    print("  smallest nonzero coefficient      : %s" % gmin)
    for e, nn in viol[:20]:
        print("  VIOLATION %s neg=%d" % (e, nn))
    print("done in %.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()

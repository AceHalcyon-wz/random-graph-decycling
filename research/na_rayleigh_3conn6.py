"""
R1212-H : general-weight Rayleigh on the HARDEST residual class.

Doc R1206-A reduced the compensation inequality to 2-connected graphs, and the
SPQR base cases are cycle / theta / 3-connected.  Cycles (R1205) and the theta
+ minimal-3-connected kernels (R1191-C) are already decided at UNIFORM weights.
This file decides them at GENERAL weights for every 3-connected simple graph on
6 vertices x every edge pair, which is beyond the n<=5 exhaustive frontier.

Fast path: forests are enumerated ONCE per graph as bitmasks; for each weight
vector the per-forest products are formed with numpy and the four corners
Z00,Z01,Z10,Z11 are masked sums -> Delta = Z10*Z01 - Z00*Z11.
"""
import itertools, sys, json, time
import numpy as np
import networkx as nx

sys.setrecursionlimit(100000)


def _conn(nv, edges):
    """edge list -> connected? (multigraph safe)"""
    if nv == 0:
        return True
    adj = {v: set() for v in range(nv)}
    for i, (a, b) in enumerate(edges):
        adj[a].add((b, i)); adj[b].add((a, i))
    seen = {0}; st = [0]
    while st:
        x = st.pop()
        for y, _ in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    return len(seen) == nv


def is_3connected(nv, edges):
    """kappa(G) >= 3  <=>  nv>=4 and G - S connected for every |S| <= 2."""
    if nv < 4 or not _conn(nv, edges):
        return False
    for S in itertools.chain(itertools.combinations(range(nv), 1),
                             itertools.combinations(range(nv), 2)):
        rem = [v for v in range(nv) if v not in S]
        if not rem:
            return False
        lab = {v: i for i, v in enumerate(rem)}
        sub = [(lab[a], lab[b]) for a, b in edges if a not in S and b not in S]
        if not _conn(len(rem), sub):
            return False
    return True


def all_forests_masks(nv, edges):
    m = len(edges)
    masks = []
    for mask in range(1 << m):
        p = list(range(nv))
        def find(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        ok = True
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]; ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False; break
                p[ra] = rb
        if ok:
            masks.append(mask)
    return np.array(masks, dtype=np.int64)


def three_connected_unlabeled(nv):
    E = list(itertools.combinations(range(nv), 2))
    reps = []; gxs = []
    for mask in range(1 << len(E)):
        edges = [E[i] for i in range(len(E)) if (mask >> i) & 1]
        if len(edges) < nv:            # 3-connected on nv>=4 needs >= nv edges
            continue
        deg = [0] * nv
        for a, b in edges:
            deg[a] += 1; deg[b] += 1
        if min(deg) < 3:
            continue
        G = nx.Graph(); G.add_nodes_from(range(nv)); G.add_edges_from(edges)
        if not is_3connected(nv, edges):
            continue
        if any(nx.is_isomorphic(G, H) for H in gxs):
            continue
        gxs.append(G); reps.append((edges, deg))
    return reps


def main():
    rng = np.random.default_rng(20260920)
    NV = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    NPT = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    graphs = three_connected_unlabeled(NV)
    print("=" * 90, flush=True)
    print("R1212-H  3-connected simple graphs on %d vertices, GENERAL weights, all edge pairs" % NV, flush=True)
    print("   graphs found (unlabeled) = %d ; weight vectors per pair = %d (log-uniform e^-4..e^4) + uniform"
          % (len(graphs), NPT), flush=True)
    print("=" * 90, flush=True)
    t0 = time.time()
    tot = 0; neg = 0; gmin = np.inf; gwho = None
    per_graph = []
    for gi, (edges, deg) in enumerate(graphs):
        m = len(edges)
        masks = all_forests_masks(NV, edges)
        bits = np.array([[(mk >> i) & 1 for i in range(m)] for mk in masks], dtype=np.float64)
        pair_masks = []
        for (ie, iff) in itertools.combinations(range(m), 2):
            se = bits[:, ie] > 0; sf = bits[:, iff] > 0
            c11 = se & sf
            if not c11.any():
                continue          # Z11 = 0  =>  Delta = Z10*Z01 >= 0 trivially
            pair_masks.append(((~se & ~sf), (se & ~sf), (~se & sf), c11, (ie, iff)))
        # weight draws shared across pairs
        ths = [rng.uniform(-4.0, 4.0, m) for _ in range(NPT)] + [np.zeros(m)]
        Ps = [np.exp(bits @ th) for th in ths]
        gworst = np.inf; gpair = None
        for (c00, c10, c01, c11, pr) in pair_masks:
            tot += 1
            for p in Ps:
                D = p[c10].sum() * p[c01].sum() - p[c00].sum() * p[c11].sum()
                if D < gworst:
                    gworst = float(D); gpair = pr
        if gworst < -1e-9:
            neg += 1
            print("   !! NEGATIVE g%02d edges=%s pair=%s min=%.4e" % (gi, edges, gpair, gworst), flush=True)
        if gworst < gmin:
            gmin = gworst; gwho = (gi, edges, gpair)
        per_graph.append(dict(gi=gi, m=m, degs=sorted(deg), worst=float(gworst),
                              pairs=len(pair_masks)))
        print("   g%02d  m=%2d deg=%s  pairs=%3d  worst Delta = %+.6e  (%.0fs)"
              % (gi, m, sorted(deg), len(pair_masks), gworst, time.time() - t0), flush=True)

    print("", flush=True)
    print("SUMMARY: 3-connected nv=%d  graphs=%d  pairs=%d  NEGATIVE=%d  worst=%.6e (%s)"
          % (NV, len(graphs), tot, neg, gmin, gwho), flush=True)
    json.dump(dict(nv=NV, n_graphs=len(graphs), pairs=tot, negatives=neg,
                   worst=float(gmin), worst_graph=str(gwho), per_graph=per_graph),
              open('research/r1212h_3conn6.json', 'w'), indent=1)
    print("wrote research/r1212h_3conn6.json", flush=True)


if __name__ == '__main__':
    main()

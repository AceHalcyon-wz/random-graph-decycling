"""R1291: GAP-4 small-n judgment (2 Bethe descriptions of the pseudoforest model).

ASCII only. NEW file; no existing file is modified.

Model (doc 随机图去环数.md, authoritative statements):
  L133  multiplicity lemma: for pseudoforest A, M(A) = #injections
        tau: E(G[A]) -> A with tau(e) in e = prod_{tree comp} s_i * 2^{#uni comp};
        M(A) = 0 if A is not a pseudoforest.
  L1640 R884-A: A induces a pseudoforest  <=>  A is an independent set of H_G
        (H_G = defect hypergraph, hyperedges = minimal non-pseudoforest sets).
  L1117 GAP-4: "H_G version vs factor-graph version Bethe free energy
        consistency" -> downgraded to a finite-beta cross-check.
  L1608 R956: Z^or = sum_A lam^|A| M(A) => the two free energies differ in
        general; on the max-solution side M = e^{o(n)} => crisis point
        insensitive to the choice.

Two exact partition functions compared here:
  (i)  SET version       Z_set(lam) = sum_{A: G[A] pf} lam^|A|
  (ii) ORIENTATION/Zhou (QZZ strict, decycling/statphys/cavity.py _edge_ok):
        Z_strict(beta) = sum over legal vertex states (empty/root/->x) of
        e^{-beta * #empty};  identity: Z_strict(beta) = e^{-n beta} Z_or(e^beta),
        Z_or(lam) = sum_A lam^|A| M(A).

Bethe free energies (BP):
  (ii) orientation factor graph: port of strict_bp / bethe_free_energy from
       research/statphys/strict_bethe_free_energy.py (exact on trees; returns
       Phi_or = (1/beta) ln Z_strict).
  (i)  hypergraph-IS BP on H_G (weight lam per included vertex; each defect
       hyperedge forbids all-ones); exact when the incidence bipartite graph
       is a forest.

Gates: (G1) M(A) formula vs brute-force injection count on all small subsets;
       (G2) IS polynomial of H_G == pf histogram (validates R884-A instances);
       (G3) brute-force Z_strict == e^{-n beta} Z_or;
       (G4) tree: Phi_or-BP == (1/beta) ln Z_or - n;
       (G5) acyclic H_G: Phi_HG-BP == (1/beta) ln Z_set.

Outputs: decycling_results/finiten/r1291_gap4_smalln.json ; stdout summary.
"""
import itertools
import json
import math
import os
import sys

import numpy as np
import networkx as nx

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_JSON = os.path.join(BASE, "decycling_results", "finiten",
                        "r1291_gap4_smalln.json")

LAMS = [0.2, 0.5, 1.0, 2.0, 5.0, 12.182494, 100.0]
BP_BETAS_SMALL = [0.5, 1.0, 2.0]
BP_BETAS_BIG = [1.0]
BRUTE_M_MAXEDGES = 9
ZSTRICT_CAP = 300000
HG_IS_MSG_CAP = 4000
# G1 (M-formula brute force) is run exhaustively for atlas n<=6 and for a
# whitelist of sampled n=8,9 graphs (cost control).
G1_SAMPLE_WHITELIST = {"rand_n8_%d" % i for i in range(1, 7)} | \
                      {"rand_n9_%d" % i for i in range(1, 5)}


# ---------------------------------------------------------------------------
# exact subset computations
# ---------------------------------------------------------------------------
def adj_from_nx(g):
    remap = {v: i for i, v in enumerate(g.nodes())}
    n = len(remap)
    adj = [[] for _ in range(n)]
    for u, v in g.edges():
        a, b = remap[u], remap[v]
        if a == b:
            continue  # ignore self loops (none in atlas)
        adj[a].append(b)
        adj[b].append(a)
    return adj


def mask_info(adj, mask):
    """(is_pseudoforest, M(A)) for the induced subgraph on mask."""
    n = len(adj)
    seen = 0
    M = 1
    for start in range(n):
        if not (mask >> start) & 1 or (seen >> start) & 1:
            continue
        stack = [start]
        seen |= 1 << start
        verts = []
        while stack:
            u = stack.pop()
            verts.append(u)
            for w in adj[u]:
                if (mask >> w) & 1 and not (seen >> w) & 1:
                    seen |= 1 << w
                    stack.append(w)
        k = len(verts)
        e2 = sum(1 for u in verts for w in adj[u] if w > u and (mask >> w) & 1)
        if e2 > k:
            return False, 0
        if e2 == k:
            M *= 2  # unicyclic component: 2 cycle orientations
        else:
            M *= k  # tree component: k root choices
    return True, M


def histograms(adj):
    """c[k] = #pf masks of size k ; s[k] = sum of M(A) over those masks."""
    n = len(adj)
    c, s = {}, {}
    for mask in range(1 << n):
        ok, M = mask_info(adj, mask)
        if ok:
            k = bin(mask).count("1")
            c[k] = c.get(k, 0) + 1
            s[k] = s.get(k, 0) + M
    return c, s


def z_from_hist(c, s, lam):
    zs = sum(v * lam ** k for k, v in c.items())
    zo = sum(v * lam ** k for k, v in s.items())
    return zs, zo


def brute_M(adj, mask, maxe=BRUTE_M_MAXEDGES):
    """Brute-force count of injections tau: E(G[A]) -> A with tau(e) in e."""
    n = len(adj)
    verts = [v for v in range(n) if (mask >> v) & 1]
    edges = [(u, w) for u in verts for w in adj[u]
             if u < w and (mask >> w) & 1]
    if len(edges) > maxe:
        return None
    cnt = 0
    for choice in itertools.product((0, 1), repeat=len(edges)):
        heads = 0
        ok = True
        for (u, w), side in zip(edges, choice):
            h = u if side == 0 else w
            b = 1 << h
            if heads & b:
                ok = False
                break
            heads |= b
        if ok:
            cnt += 1
    return cnt


def minimal_defects(adj):
    n = len(adj)
    pf = [mask_info(adj, m)[0] for m in range(1 << n)]
    out = []
    for mask in range(1 << n):
        if pf[mask]:
            continue
        minimal = True
        for v in range(n):
            if (mask >> v) & 1 and not pf[mask & ~(1 << v)]:
                minimal = False
                break
        if minimal:
            out.append(mask)
    return out, pf


def is_counts(n, hyper):
    """Independent-set counts of the hypergraph, by size."""
    c = {}
    for mask in range(1 << n):
        ok = True
        for h in hyper:
            if (h & mask) == h:
                ok = False
                break
        if ok:
            k = bin(mask).count("1")
            c[k] = c.get(k, 0) + 1
    return c


# ---------------------------------------------------------------------------
# strict (Zhou/QZZ) model: exact brute force + BP  (ports; see module docstring)
# ---------------------------------------------------------------------------
EMPTY = -2  # state encoding: EMPTY = -2, ROOT = -1, j >= 0 = points to j


def edge_ok(Ai, Aj, i, j):
    """Port of decycling/statphys/cavity.py _edge_ok (five legal modes)."""
    EM = EMPTY
    if Ai == EM and Aj == EM:
        return True
    if Ai == EM and Aj != EM and Aj != i:
        return True
    if Aj == EM and Ai != EM and Ai != j:
        return True
    if Ai == j and Aj != EM and Aj != i:
        return True
    if Aj == i and Ai != EM and Ai != j:
        return True
    return False


def z_strict_bruteforce(adj, beta, cap=ZSTRICT_CAP):
    n = len(adj)
    states = [[EMPTY, -1] + list(adj[i]) for i in range(n)]
    prod = 1
    for st in states:
        prod *= len(st)
    if prod > cap:
        return None
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    Z = 0.0
    for combo in itertools.product(*states):
        ok = True
        for (i, j) in edges:
            if not edge_ok(combo[i], combo[j], i, j):
                ok = False
                break
        if ok:
            e = sum(1 for a in combo if a == EMPTY)
            Z += math.exp(-beta * e)
    return Z


def lse(*args):
    m = max(args)
    if m == -math.inf:
        return m
    return m + math.log(sum(math.exp(a - m) for a in args))


def strict_bp(adj, beta, iters=4000, tol=1e-12, damp=0.5, n_start=3, seed=0):
    """Port of research/statphys/strict_bethe_free_energy.py::strict_bp."""
    n = len(adj)
    if not any(adj):
        return {}, True
    rng = np.random.default_rng(seed)
    best, best_conv = None, False
    for _s in range(n_start):
        msg = {(i, j): (rng.uniform(-1, 0), rng.uniform(-1, 0),
                        rng.uniform(-1, 0))
               for i in range(n) for j in adj[i]}
        conv = False
        for _ in range(iters):
            new = {}
            for i in range(n):
                K_all = adj[i]
                for j in K_all:
                    K = [k for k in K_all if k != j]
                    lb0 = -beta + sum(msg[(k, i)][0] for k in K) if K else -beta
                    lbR = sum(msg[(k, i)][1] for k in K) if K else 0.0
                    lbX = {}
                    for x in K:
                        ss = sum(msg[(k, i)][1] for k in K if k != x)
                        lbX[x] = msg[(x, i)][2] + ss
                    rest = [lbX[x] for x in K]
                    n0 = lse(lb0, lbR, *rest)
                    nR = lse(lb0, lbR)
                    nX = lse(lbR, *rest) if rest else lbR
                    o = msg[(i, j)]
                    new[(i, j)] = (damp * n0 + (1 - damp) * o[0],
                                   damp * nR + (1 - damp) * o[1],
                                   damp * nX + (1 - damp) * o[2])
            diff = max(max(abs(new[k][t] - msg[k][t]) for t in range(3))
                       for k in msg)
            msg = new
            if diff < tol:
                conv = True
                break
        if conv:
            return msg, True
        best = msg
    return best, best_conv


def strict_bethe_free_energy(adj, beta, msg):
    """Port of ...::bethe_free_energy. Returns Phi = (1/beta) ln Z_strict."""
    if not msg:
        n = len(adj)
        return (n * math.log(1.0 + math.exp(beta))) / beta - n
    lnz_sum = 0.0
    for i in range(len(adj)):
        K = adj[i]
        lb0 = -beta + sum(msg[(k, i)][0] for k in K) if K else -beta
        lbR = sum(msg[(k, i)][1] for k in K) if K else 0.0
        lbX = [msg[(x, i)][2] + sum(msg[(k, i)][1] for k in K if k != x)
               for x in K]
        lnz_sum += lse(lb0, lbR, *lbX) if K else lse(lb0, lbR)
    lnz_edge = 0.0
    for i in range(len(adj)):
        for j in adj[i]:
            if i >= j:
                continue
            Ki = [k for k in adj[i] if k != j]
            Kj = [k for k in adj[j] if k != i]
            lb0i = -beta + sum(msg[(k, i)][0] for k in Ki) if Ki else -beta
            lbRi = sum(msg[(k, i)][1] for k in Ki) if Ki else 0.0
            lbXi = [msg[(x, i)][2] + sum(msg[(k, i)][1] for k in Ki if k != x)
                    for x in Ki]
            lb0j = -beta + sum(msg[(k, j)][0] for k in Kj) if Kj else -beta
            lbRj = sum(msg[(k, j)][1] for k in Kj) if Kj else 0.0
            lbXj = [msg[(x, j)][2] + sum(msg[(k, j)][1] for k in Kj if k != x)
                    for x in Kj]
            alive_i = lse(lbRi, *lbXi) if lbXi else lbRi
            alive_j = lse(lbRj, *lbXj) if lbXj else lbRj
            m1 = lb0i + lb0j
            m2 = lb0i + alive_j
            m3 = alive_i + lb0j
            m4 = lbRi + alive_j
            m5 = lbRj + alive_i
            lnz_edge += lse(m1, m2, m3, m4, m5)
    return (lnz_sum - lnz_edge) / beta


# ---------------------------------------------------------------------------
# hypergraph independent-set BP on H_G
# ---------------------------------------------------------------------------
def hg_is_bp(n, beta, hyper, iters=3000, tol=1e-12, damp=0.5, n_start=4,
             seed=0):
    """BP for Z = sum_{S independent} lam^|S|, lam = e^beta. Returns (Phi, conv)."""
    lam = math.exp(beta)
    if not hyper:
        return n * math.log(1.0 + lam) / beta, True
    fac = []
    for h in hyper:
        vs = [v for v in range(n) if (h >> v) & 1]
        fac.append(vs)
    v2f = [[] for _ in range(n)]
    for a, vs in enumerate(fac):
        for v in vs:
            v2f[v].append(a)
    rng = np.random.default_rng(seed)
    best, best_gap = None, math.inf
    for _s in range(n_start):
        u = {}
        w = {}
        for v in range(n):
            for a in v2f[v]:
                u[(v, a)] = np.array([1.0 + 0.3 * rng.random(),
                                      1.0 + 0.3 * rng.random()])
        for a, vs in enumerate(fac):
            for v in vs:
                w[(a, v)] = np.array([1.0 + 0.3 * rng.random(),
                                      1.0 + 0.3 * rng.random()])
        conv = False
        diff = math.inf
        for _ in range(iters):
            nu, nw = {}, {}
            for (v, a) in u:
                vec = np.array([1.0, lam])
                for a2 in v2f[v]:
                    if a2 != a:
                        vec = vec * w[(a2, v)]
                s = float(vec.sum())
                nu[(v, a)] = vec / s if s > 0 else np.array([0.5, 0.5])
            for (a, v) in w:
                tot, ones = 1.0, 1.0
                for x in fac[a]:
                    if x != v:
                        tot *= float(u[(x, a)].sum())
                        ones *= float(u[(x, a)][1])
                vec = np.array([tot, tot - ones])
                if vec[1] < 0:
                    vec[1] = 0.0
                s = float(vec.sum())
                nw[(a, v)] = vec / s if s > 0 else np.array([1.0, 0.0])
            diff = 0.0
            for k in u:
                diff = max(diff, float(np.abs(nu[k] - u[k]).max()))
            for k in w:
                diff = max(diff, float(np.abs(nw[k] - w[k]).max()))
            for k in u:
                u[k] = damp * nu[k] + (1 - damp) * u[k]
            for k in w:
                w[k] = damp * nw[k] + (1 - damp) * w[k]
            if diff < tol:
                conv = True
                break
        # Bethe free energy (gauge invariant under cavity normalization)
        phi = 0.0
        for v in range(n):
            vec = np.array([1.0, lam])
            for a in v2f[v]:
                vec = vec * w[(a, v)]
            phi += math.log(float(vec.sum()))
        for a, vs in enumerate(fac):
            tot, ones = 1.0, 1.0
            for x in vs:
                tot *= float(u[(x, a)].sum())
                ones *= float(u[(x, a)][1])
            zh = tot - ones
            if zh <= 0:
                return None, False
            phi += math.log(zh)
        for (v, a) in u:
            zvh = float(u[(v, a)][0] * w[(a, v)][0]
                        + u[(v, a)][1] * w[(a, v)][1])
            if zvh <= 0:
                return None, False
            phi -= math.log(zvh)
        phi /= beta
        if conv:
            return phi, True
        if diff < best_gap:
            best, best_gap = phi, diff
    return best, False


# ---------------------------------------------------------------------------
# graph collection
# ---------------------------------------------------------------------------
def collect_graphs():
    graphs = []
    atlas = nx.graph_atlas_g()
    for idx, g in enumerate(atlas):
        if g.number_of_nodes() == 0:
            continue
        if nx.is_connected(g):
            graphs.append(dict(name="atlas%d" % idx, n=g.number_of_nodes(),
                               adj=adj_from_nx(g), tag="atlas"))
    rng = np.random.default_rng(1291)
    for n, quota in ((8, 25), (9, 15)):
        got = 0
        ps = [0.25, 0.35, 0.45, 0.6, 0.8]
        tries = 0
        while got < quota and tries < 400:
            tries += 1
            p = ps[tries % len(ps)]
            g = nx.gnp_random_graph(n, p, seed=int(rng.integers(1e9)))
            if nx.is_connected(g):
                got += 1
                graphs.append(dict(name="rand_n%d_%d" % (n, got),
                                   n=n, adj=adj_from_nx(g), tag="sample"))
    named = [("K8", nx.complete_graph(8)),
             ("cube3", nx.hypercube_graph(3)),
             ("wheel8", nx.wheel_graph(8)),
             ("K44", nx.complete_bipartite_graph(4, 4)),
             ("K9", nx.complete_graph(9)),
             ("K333", nx.complete_multipartite_graph(3, 3, 3))]
    for nm, g in named:
        graphs.append(dict(name=nm, n=g.number_of_nodes(),
                           adj=adj_from_nx(g), tag="sample"))
    for n in range(2, 15):
        graphs.append(dict(name="P%d" % n, n=n,
                           adj=adj_from_nx(nx.path_graph(n)), tag="path"))
    for n in range(3, 15):
        graphs.append(dict(name="C%d" % n, n=n,
                           adj=adj_from_nx(nx.cycle_graph(n)), tag="cycle"))
    for n in range(3, 9):
        graphs.append(dict(name="K2_%d" % n, n=n + 2,
                           adj=adj_from_nx(nx.complete_bipartite_graph(2, n)),
                           tag="k2n"))
    return graphs


def hg_incidence_is_forest(n, hyper):
    if not hyper:
        return True
    B = nx.Graph()
    B.add_nodes_from(range(n))
    for a, h in enumerate(hyper):
        fnode = n + a
        B.add_node(fnode)
        for v in range(n):
            if (h >> v) & 1:
                B.add_edge(v, fnode)
    return nx.is_forest(B)


def main():
    graphs = collect_graphs()
    out = dict(
        meta=dict(
            script="research/finiten/r1291_gap4_smalln.py",
            purpose=("GAP-4 small-n judgment: exact Z_set vs Z_or and the two "
                     "Bethe free energies (H_G hypergraph-IS vs orientation "
                     "factor graph)"),
            doc_refs=dict(
                multiplicity_lemma="random-graph doc L133",
                gap4_downgrade="random-graph doc L1117",
                r956="random-graph doc L1608",
                r884a="random-graph doc L1640",
                gap4_plan="random-graph doc L1389"),
            conventions=("lam = e^beta; Z_strict(beta) = e^{-n beta} "
                         "Z_or(e^beta); Phi_or-BP = (1/beta) ln Z_strict; "
                         "Phi_HG-BP = (1/beta) ln Z_set (Bethe value)"),
            lams=LAMS, bp_betas_small=BP_BETAS_SMALL,
            bp_betas_big=BP_BETAS_BIG,
            n_graphs=len(graphs)),
        gates={}, graphs=[], summary={})
    g1_checks = 0
    g1_mismatch = 0
    g2_mismatch = 0
    g3_checks = 0
    g3_max_rel = 0.0
    g4_max = 0.0
    g4_count = 0
    g5_max = 0.0
    g5_count = 0
    g5_graphs = []
    bp_or_err = []
    bp_is_err = []
    bp_or_all = []
    bp_is_all = []

    per_lam_max = {lam: (0.0, None) for lam in LAMS}
    per_lam_by_n = {lam: {} for lam in LAMS}

    for gi, gd in enumerate(graphs):
        n = gd["n"]
        adj = gd["adj"]
        m = sum(len(a) for a in adj) // 2
        c, s = histograms(adj)
        zs_list, zo_list, R_list = [], [], []
        for lam in LAMS:
            zs, zo = z_from_hist(c, s, lam)
            zs_list.append(zs)
            zo_list.append(zo)
            R_list.append(math.log(zo / zs))
        entry = dict(name=gd["name"], tag=gd["tag"], n=n, m=m,
                     hist={str(k): [c[k], s[k]] for k in sorted(c)},
                     Zset=zs_list, Zor=zo_list, R=R_list,
                     R_per_n=[r / n for r in R_list])
        for lam, r in zip(LAMS, R_list):
            if r > per_lam_max[lam][0]:
                per_lam_max[lam] = (r, gd["name"])
            per_lam_by_n[lam].setdefault(n, []).append(r)

        # ---- G1: M formula vs brute-force injection count
        do_g1 = (n <= 6 and gd["tag"] == "atlas") or \
            (gd["name"] in G1_SAMPLE_WHITELIST)
        if do_g1:
            cap = min(BRUTE_M_MAXEDGES, n + 1)
            for mask in range(1 << n):
                bm = brute_M(adj, mask, maxe=cap)
                if bm is None:
                    continue
                fm = mask_info(adj, mask)
                fval = fm[1] if fm[0] else 0
                g1_checks += 1
                if fval != bm:
                    g1_mismatch += 1

        # ---- H_G and G2
        hg = None
        hg_n = None
        hg_ok = None
        hg_forest = None
        hyper = []
        if n <= 9:
            hyper, _pf = minimal_defects(adj)
            hg = [[v for v in range(n) if (h >> v) & 1] for h in hyper]
            hg_n = len(hyper)
            isc = is_counts(n, hyper)
            hg_ok = (isc == c)
            if not hg_ok:
                g2_mismatch += 1
            hg_forest = hg_incidence_is_forest(n, hyper)

        # ---- G3: brute-force Z_strict vs e^{-n beta} Z_or (beta = 1.0)
        if n <= 5:
            zst = z_strict_bruteforce(adj, 1.0)
            if zst is not None:
                zo1 = z_from_hist(c, s, math.e)[1]
                ref = math.exp(-n * 1.0) * zo1
                if ref > 0:
                    rel = abs(zst / ref - 1.0)
                    g3_checks += 1
                    g3_max_rel = max(g3_max_rel, rel)

        # ---- BP
        bp = {}
        do_bp = (n <= 5 and gd["tag"] == "atlas") or \
            (gd["tag"] == "sample") or \
            (gd["tag"] in ("path", "cycle", "k2n") and n <= 12)
        if do_bp:
            betas = BP_BETAS_SMALL if n <= 5 else BP_BETAS_BIG
            for beta in betas:
                lam = math.exp(beta)
                zs_e, zo_e = z_from_hist(c, s, lam)
                fe_set = math.log(zs_e) / beta
                fe_or = math.log(zo_e) / beta - n  # = (1/beta) ln Z_strict
                msg, conv = strict_bp(adj, beta,
                                      iters=600 if n <= 5 else 500,
                                      tol=1e-10, damp=0.6, n_start=2,
                                      seed=7 + gi)
                phi_or = strict_bethe_free_energy(adj, beta, msg)
                d_or = phi_or - fe_or
                if conv:
                    bp_or_err.append(abs(d_or))
                bp_or_all.append(bool(conv))
                phi_is = None
                conv_is = None
                d_is = None
                if hg_n == 0:
                    phi_is = n * math.log(1.0 + lam) / beta
                    conv_is = True
                elif hg_n is not None and sum(len(v) for v in hg) <= HG_IS_MSG_CAP:
                    phi_is, conv_is = hg_is_bp(n, beta, hyper, iters=600,
                                               tol=1e-10, damp=0.6, n_start=2,
                                               seed=11 + gi)
                if phi_is is not None:
                    d_is = phi_is - fe_set
                    if conv_is:
                        bp_is_err.append(abs(d_is))
                    bp_is_all.append(bool(conv_is))
                bp[str(beta)] = dict(
                    phi_or_bp=phi_or, conv_or=bool(conv), d_or=d_or,
                    phi_is_bp=phi_is, conv_is=conv_is, d_is=d_is,
                    fe_set_exact=fe_set, fe_or_exact=fe_or)
                # G4 tree gate
                if gd["tag"] == "path" or (m == n - 1 and n <= 7 and
                                           gd["tag"] == "atlas"):
                    if conv:
                        g4_count += 1
                        g4_max = max(g4_max, abs(d_or))
                # G5 acyclic-H_G gate
                if hg_forest and hg_n is not None and hg_n > 0 and \
                        phi_is is not None and conv_is:
                    g5_count += 1
                    g5_max = max(g5_max, abs(d_is))
                    if len(g5_graphs) < 6:
                        g5_graphs.append((gd["name"], n, hg_n, abs(d_is)))
        entry["hg"] = hg
        entry["hg_n"] = hg_n
        entry["hg_is_ok"] = hg_ok
        entry["hg_forest"] = hg_forest
        entry["bp"] = bp if bp else None
        out["graphs"].append(entry)

    out["gates"] = dict(
        G1_M_formula=dict(checks=g1_checks, mismatch=g1_mismatch),
        G2_HG_IS_vs_Zset=dict(mismatch_graphs=g2_mismatch),
        G3_strict_vs_Zor=dict(checks=g3_checks, max_rel_diff=g3_max_rel),
        G4_tree_orBP=dict(checks=g4_count, max_abs_diff=g4_max),
        G5_acyclic_HG_isBP=dict(checks=g5_count, max_abs_diff=g5_max,
                                examples=g5_graphs),
        BP_or=dict(n_runs=len(bp_or_all), n_conv=sum(bp_or_all),
                   max_abs_err_converged=(max(bp_or_err) if bp_or_err
                                          else None)),
        BP_is=dict(n_runs=len(bp_is_all), n_conv=sum(bp_is_all),
                   max_abs_err_converged=(max(bp_is_err) if bp_is_err
                                          else None)),
    )

    # ---- scaling summaries
    fam = {}
    for gd in out["graphs"]:
        if gd["tag"] in ("path", "cycle", "k2n"):
            fam[gd["name"]] = dict(n=gd["n"], R=gd["R"],
                                   R_per_n=gd["R_per_n"])
    out["families"] = fam
    summ = {}
    for lam in LAMS:
        by_n = per_lam_by_n[lam]
        ns = sorted(by_n)
        summ[str(lam)] = dict(
            max_R=per_lam_max[lam][0], max_R_graph=per_lam_max[lam][1],
            median_R_per_n_by_n={str(kk): float(np.median(by_n[kk]))
                                 for kk in ns})
    out["summary"] = summ

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=1)
    print("WROTE", OUT_JSON)
    print("GATES", json.dumps(out["gates"], default=float))
    for lam in LAMS:
        s = summ[str(lam)]
        print("lam=%.4g max_R=%.6f (%s) med_R(n=7)=%.6f" %
              (lam, s["max_R"], s["max_R_graph"],
               s["median_R_per_n_by_n"].get("7", float("nan"))))
    for nm in ("P6", "P10", "P14", "C6", "C10", "C14"):
        if nm in fam:
            print(nm, "R=", [round(x, 6) for x in fam[nm]["R"]])
    for bet in BP_BETAS_SMALL:
        acc = [gd["bp"][str(bet)] for gd in out["graphs"]
               if gd["bp"] and str(bet) in gd["bp"]]
        dserr = [a["d_or"] for a in acc if a["conv_or"]]
        dderr = [a["d_is"] for a in acc
                 if a["d_is"] is not None and a["conv_is"]]
        nconv = sum(1 for a in acc if a["conv_or"])
        nconvi = sum(1 for a in acc if a["conv_is"])
        print("beta=%.2f: or runs=%d conv=%d max|d_or|=%.3e | "
              "is runs=%d conv=%d max|d_is|=%.3e" %
              (bet, len(acc), nconv,
               max(abs(x) for x in dserr) if dserr else 0.0, len(acc), nconvi,
               max(abs(x) for x in dderr) if dderr else 0.0))


if __name__ == "__main__":
    main()

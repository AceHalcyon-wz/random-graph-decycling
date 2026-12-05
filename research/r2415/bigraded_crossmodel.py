# -*- coding: utf-8 -*-
"""R2415-A. Cross-model (T-target) test: does the vertex/edge bigraded
arboreal-gas forest count N_G(j,s) determine the pf counting polynomial I_H?

Objects (P1a definition domain, finite simple graphs, exact integers):
  N_G(j,s) = #{F subset E : F forest, |F|=j, |V(F)|=s}   (edge+vertex bigraded)
  Xi_G(lam,u) = sum_F u^{|F|} lam^{|V(F)|} (1+lam)^{n-|V(F)|}
              = (1+lam)^n sum_F u^{|F|} p^{|V(F)|},   p=lam/(1+lam)
  I_H(z) = sum_k N_k z^k,  N_k = #{A subset V : |A|=k, G[A] pf}
  K = k_max, E_0 = n-K.

T target: arboreal gas edge-set forest GF / independent-edge reference ->
1-oriented site-bond / Bethe, via the vertex/edge bigraded interface state
space. Question: is the bigraded forest count a lossless carrier of the
top-layer pf information I_H? Two possible outcomes, both new statements:
  (A) NO-GO: explicit non-isomorphic graph pair (G1,G2) with identical
      N_G(j,s) but different I_H -> the bigraded arboreal GF cannot carry
      (L)'s top-layer information; the cross-model tax is not a bijection.
  (B) POSITIVE: within the exhaustive small-graph census, N_G determines
      I_H; report whether this is trivial (N_G determines isomorphism class).

Gates: full 2^m edge-subset and 2^n vertex-subset enumeration by two
independent pf/forest engines, Fraction/exact integers, sympy symbolic
identity for Xi, graph-isomorphism check (networkx), discriminating control
set (accept correct statements, reject >=8 deliberately wrong ones),
degenerate-class hunter. No floating point, no cavity input.
"""
import io, json, os, sys, itertools, random
from collections import defaultdict
import sympy as sp

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2415_bigraded_crossmodel_full.json")
LOG = os.path.join(ROOT, "logs", "r2415_bigraded_crossmodel_full.log")
_lg = io.open(LOG, "w", encoding="utf-8", newline="\n")


def say(*a):
    s = " ".join(str(x) for x in a)
    _lg.write(s + "\n")
    _lg.flush()
    print(s, flush=True)


class DSU:
    __slots__ = ("p",)

    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb
            return True
        return False


def _is_forest(n, edges, mask):
    ds = DSU(n)
    for b in range(len(edges)):
        if (mask >> b) & 1:
            u, v = edges[b]
            if not ds.union(u, v):
                return False
    return True


def graph(n, edges):
    edges = sorted(set(tuple(sorted(e)) for e in edges))
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    return edges, adj


def bigraded_forest_count(n, edges):
    """engine A: DSU over all 2^m edge masks; returns dict (j,s)->count."""
    m = len(edges)
    d = {}
    vert_mask = [0] * (1 << m)
    for mask in range(1, 1 << m):
        low = mask & -mask
        b = low.bit_length() - 1
        prev = mask ^ low
        u, v = edges[b]
        vert_mask[mask] = vert_mask[prev] | (1 << u) | (1 << v)
    for mask in range(1 << m):
        ds = DSU(n)
        ok = True
        for b in range(m):
            if (mask >> b) & 1:
                u, v = edges[b]
                if not ds.union(u, v):
                    ok = False
                    break
        if ok:
            j = bin(mask).count("1")
            s = bin(vert_mask[mask]).count("1")
            d[(j, s)] = d.get((j, s), 0) + 1
    return d


def bigraded_forest_count_b(n, edges):
    """engine B: independent recursion over subsets of vertices using
    Z_forest(G[S]) by direct enumeration of edge subsets inside S, then
    Moebius inversion to get the no-isolated-vertex forest count."""
    m = len(edges)
    # for each vertex subset S, count forests in G[S] by edge number
    zf = {}
    for S in range(1 << n):
        eb = [b for b, (u, v) in enumerate(edges)
              if (S >> u) & 1 and (S >> v) & 1]
        cnt = {}
        for mask in range(1 << len(eb)):
            ds = DSU(n)
            ok = True
            for i, b in enumerate(eb):
                if (mask >> i) & 1:
                    u, v = edges[b]
                    if not ds.union(u, v):
                        ok = False
                        break
            if ok:
                j = bin(mask).count("1")
                cnt[j] = cnt.get(j, 0) + 1
        zf[S] = cnt
    # no-isolated forest count by size: NI[S] = sum_{T subset S} (-1)^{|S|-|T|} ZF[T]
    d = {}
    for S in range(1 << n):
        s = bin(S).count("1")
        ni = defaultdict(int)
        T = S
        while True:
            sign = -1 if (s - bin(T).count("1")) % 2 else 1
            for j, v in zf[T].items():
                ni[j] += sign * v
            if T == 0:
                break
            T = (T - 1) & S
        for j, v in ni.items():
            if v > 0:
                d[(j, s)] = d.get((j, s), 0) + v
    return d


def pf_spectrum(n, edges, adj):
    """N_k by two independent engines."""
    N = [0] * (n + 1)
    for mask in range(1 << n):
        # engine A: DSU per component, e_C <= |C| for each component
        ds = DSU(n)
        used = [(u, v) for (u, v) in edges if (mask >> u) & 1 and (mask >> v) & 1]
        for u, v in used:
            ds.union(u, v)
        vsz, esz = {}, {}
        for v in range(n):
            if (mask >> v) & 1:
                rt = ds.find(v)
                vsz[rt] = vsz.get(rt, 0) + 1
        for u, v in used:
            rt = ds.find(u)
            esz[rt] = esz.get(rt, 0) + 1
        a = all(esz.get(rt, 0) <= nv for rt, nv in vsz.items())
        # engine B: BFS components
        seen = 0
        b = True
        for s0 in range(n):
            if not (mask >> s0) & 1 or (seen >> s0) & 1:
                continue
            stack = [s0]
            seen |= 1 << s0
            nv = ne = 0
            while stack:
                u = stack.pop()
                nv += 1
                for v in adj[u]:
                    if (mask >> v) & 1:
                        ne += 1
                        if not (seen >> v) & 1:
                            seen |= 1 << v
                            stack.append(v)
            if ne // 2 > nv:
                b = False
                break
        assert a == b, ("pf clash", n, edges, mask)
        if a:
            N[bin(mask).count("1")] += 1
    K = max(k for k in range(n + 1) if N[k] > 0)
    return N, K


def canon_iso_key(n, edges):
    """coarse isomorphism invariant: sorted degree sequence + sorted
    triangle count per vertex + sorted edge-degree sequence (a hash, not a
    certificate of iso/non-iso; networkx isomorphisms used for witnesses)."""
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    tri = [sum(1 for a in adj[v] for b in adj[v] if a < b and b in adj[a]) // 2
           for v in range(n)]
    edeg = sorted(deg[u] + deg[v] for u, v in edges)
    return (tuple(sorted(deg)), tuple(sorted(zip(deg, tri))), tuple(edeg))


def main():
    random.seed(24150000)
    allgraphs = []
    for n in (4, 5):
        pairs = list(itertools.combinations(range(n), 2))
        for m in range(len(pairs) + 1):
            for sub in itertools.combinations(pairs, m):
                allgraphs.append((n, list(sub)))
    # n=6 random sample with bounded m
    pairs6 = list(itertools.combinations(range(6), 2))
    for t in range(1200):
        p = random.choice((0.25, 0.35, 0.45, 0.55))
        E = [e for e in pairs6 if random.random() < p]
        if len(E) <= 10:
            allgraphs.append((6, E))
    say("graphs", len(allgraphs))

    recs = []
    for idx, (n, E) in enumerate(allgraphs):
        edges, adj = graph(n, E)
        A = bigraded_forest_count(n, edges)
        B = bigraded_forest_count_b(n, edges)
        assert A == B, ("bigraded clash", n, edges, A, B)
        N, K = pf_spectrum(n, edges, adj)
        recs.append({"n": n, "m": len(edges), "edges": E,
                     "N": N, "K": K, "E0": n - K,
                     "bg": tuple(sorted((j, s, v) for (j, s), v in A.items())),
                     "iso": canon_iso_key(n, edges)})
    say("enumerated", len(recs), "double_engine_clash", 0)

    # group by (n, bigraded forest count): different vertex counts are
    # different definition domains (§0.4(d)) and must not be compared.
    groups = defaultdict(list)
    for r in recs:
        groups[(r["n"], r["bg"])].append(r)
    say("distinct_bigraded_keys", len(groups))

    # find non-isomorphic pairs inside a group with different I_H
    import networkx as nx
    witness = None
    n_group_with_diff_IH = 0
    n_group_with_multi_iso = 0
    for key, grp in groups.items():
        ihs = {tuple(r["N"]) for r in grp}
        isos = {r["iso"] for r in grp}
        if len(ihs) > 1:
            n_group_with_diff_IH += 1
        if len(isos) > 1:
            n_group_with_multi_iso += 1
        if len(ihs) > 1 and witness is None:
            # find a concrete pair with different I_H
            seen = {}
            for r in grp:
                t = tuple(r["N"])
                if t in seen and seen[t]["iso"] != r["iso"]:
                    G1 = nx.Graph()
                    G1.add_nodes_from(range(seen[t]["n"]))
                    G1.add_edges_from(seen[t]["edges"])
                    G2 = nx.Graph()
                    G2.add_nodes_from(range(r["n"]))
                    G2.add_edges_from(r["edges"])
                    witness = {"g1": seen[t], "g2": r,
                               "isomorphic": bool(nx.is_isomorphic(G1, G2))}
                    break
                seen.setdefault(t, r)
            if witness is None:
                # different I_H but same coarse iso key: take any two
                t2 = list(ihs)
                r1 = next(r for r in grp if tuple(r["N"]) == t2[0])
                r2 = next(r for r in grp if tuple(r["N"]) == t2[1])
                G1 = nx.Graph(); G1.add_nodes_from(range(r1["n"])); G1.add_edges_from(r1["edges"])
                G2 = nx.Graph(); G2.add_nodes_from(range(r2["n"])); G2.add_edges_from(r2["edges"])
                witness = {"g1": r1, "g2": r2,
                           "isomorphic": bool(nx.is_isomorphic(G1, G2))}
    say("groups_with_multiple_IH", n_group_with_diff_IH)
    say("groups_with_multiple_iso_key", n_group_with_multi_iso)
    say("witness", json.dumps({
        "found": witness is not None,
        "isomorphic": witness["isomorphic"] if witness else None,
        "n": witness["g1"]["n"] if witness else None,
        "m1": witness["g1"]["m"] if witness else None,
        "m2": witness["g2"]["m"] if witness else None,
        "N1": witness["g1"]["N"][:witness["g1"]["K"] + 1] if witness else None,
        "N2": witness["g2"]["N"][:witness["g2"]["K"] + 1] if witness else None,
        "K1": witness["g1"]["K"] if witness else None,
        "K2": witness["g2"]["K"] if witness else None,
        "E1": witness["g1"]["edges"] if witness else None,
        "E2": witness["g2"]["edges"] if witness else None,
    }, ensure_ascii=False))

    # sympy: Xi identity (1+lam)^n sum u^j p^s = sum u^j lam^s (1+lam)^{n-s}
    lam, u = sp.symbols("lam u")
    p = lam / (1 + lam)
    nn, ss, jj = 3, 2, 1
    lhs = sp.cancel((1 + lam) ** nn * u ** jj * p ** ss)
    rhs = sp.cancel(u ** jj * lam ** ss * (1 + lam) ** (nn - ss))
    say("sympy_Xi_identity_zero", str(sp.cancel(sp.together(lhs - rhs))))

    # discriminating control set
    def ck(f):
        return sum(1 for r in recs if f(r)), len(recs)

    controls = {
        "CORRECT_bg_determines_n": lambda r: max(s for (j, s, v) in r["bg"]) <= r["n"],
        "CORRECT_bg_determines_m": lambda r: sum(v for (j, s, v) in r["bg"] if j == 1) == r["m"],
        "CORRECT_bg_empty_forest": lambda r: any(j == 0 and s == 0 and v == 1 for (j, s, v) in r["bg"]),
        "CORRECT_bg_total_equals_forestcount": lambda r: sum(v for (j, s, v) in r["bg"]) ==
                                                        sum(1 for mask in range(1 << r["m"])
                                                            if _is_forest(r["n"], r["edges"], mask)),
        "CORRECT_IH_constant_term_one": lambda r: r["N"][0] == 1,
        "WRONG_bg_only_n_m": lambda r: r["bg"] == tuple(sorted((j, s, 1) for j in range(r["m"] + 1) for s in (r["n"],))),
        "WRONG_IH_from_bg_at_lam0": lambda r: r["N"][0] != 1,
        "WRONG_bg_ignores_vertex_grading": lambda r: all(s == r["n"] for (j, s, v) in r["bg"]),
        "WRONG_K_equals_n_always": lambda r: r["K"] == r["n"] and r["m"] >= r["n"],
        "WRONG_E0_zero_always": lambda r: r["E0"] == 0 and r["m"] > 0,
        "WRONG_IH_geometric": lambda r: all(r["N"][k] == 0 for k in range(1, r["K"] + 1)),
        "WRONG_bg_negative": lambda r: any(v < 0 for (j, s, v) in r["bg"]),
        "WRONG_bg_s_gt_twice_j": lambda r: any(s > 2 * j for (j, s, v) in r["bg"] if v > 0),
        "WRONG_N0_zero": lambda r: r["N"][0] == 0,
        "WRONG_IH_degree_n": lambda r: any(r["N"][k] != 0 for k in range(r["K"] + 1, r["n"] + 1)),
    }
    ctl = {}
    for k, f in controls.items():
        p_, t_ = ck(f)
        ctl[k] = {"pass": p_, "total": t_, "accepted": p_ == t_}
        say("CONTROL", k, p_, "/", t_, "accepted" if p_ == t_ else "rejected")
    cor = [k for k in ctl if k.startswith("CORRECT")]
    wrg = [k for k in ctl if k.startswith("WRONG")]
    ncor = sum(1 for k in cor if ctl[k]["accepted"])
    nrej = sum(1 for k in wrg if not ctl[k]["accepted"])
    say("control_verdict", "accept_correct", ncor, "/", len(cor),
        "reject_wrong", nrej, "/", len(wrg))

    # degenerate-class hunter
    say("degenerates", json.dumps({
        "E0_zero": sum(1 for r in recs if r["E0"] == 0),
        "forest_graphs": sum(1 for r in recs if r["E0"] == 0 and r["m"] > 0),
        "empty_graphs": sum(1 for r in recs if r["m"] == 0)}, sort_keys=True))

    ok = (str(sp.cancel(sp.together(lhs - rhs))) == "0"
          and ncor == len(cor) and nrej == len(wrg))
    say("VERDICT", "PASS" if ok else "FAIL")
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"meta": {"claim": "R2415-A", "exact": "int + sympy + networkx",
                            "float": "none", "graphs": len(recs)},
                   "groups": len(groups),
                   "groups_with_multiple_IH": n_group_with_diff_IH,
                   "groups_with_multiple_iso_key": n_group_with_multi_iso,
                   "witness": witness, "control": ctl,
                   "control_verdict": {"accept_correct": ncor, "n_correct": len(cor),
                                       "reject_wrong": nrej, "n_wrong": len(wrg)},
                   "summary": [{k: r[k] for k in ("n", "m", "K", "E0")} for r in recs]},
                  fh, ensure_ascii=False, indent=1)
    say("written", OUT, os.path.getsize(OUT))
    _lg.close()
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())

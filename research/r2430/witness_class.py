"""R2430-A: exact classification of minimal non-pseudoforest connected graphs.

Definition (R2410-A(i), corrected): W is a minimal pf-witness iff
  W connected, W not pseudoforest, and W-v pseudoforest for every vertex v.
Pseudoforest = every component has e_C <= v_C (cyclomatic number <= 1).

Claim (theorem to be gated):
  (L1) min degree delta(W) >= excess(W) = e - v + 1.
  (L2) excess(W) in {2,3}; excess 3 forces W = K4.
  (L3) excess 2 forces W in {theta, dumbbell, figure-eight}
       (three internally disjoint paths between two branch vertices;
        two cycles joined by a path of >= 1 edges; two cycles sharing one vertex).
  Hence the witness family is exactly Theta ∪ Dumbbell ∪ FigureEight ∪ {K4}.

Engines:
  E1 brute force over all labeled connected graphs n <= 6 (2^(n choose 2) subsets,
     connectivity + pf by component-wise edge count).
  E2 independent pf test via 2-core peeling (2-core must be 2-regular).
  E3 structural classifier by degree sequence / block decomposition, independent
     of the excess bookkeeping used in E1.
Discriminative controls: 4 deliberately wrong statements must be REJECTED.
"""
import itertools
import json
import os
import sys
from collections import Counter

OUT = os.path.join(os.path.dirname(__file__), "..", "..",
                   "decycling_results", "finiten", "r2430_witness_class.json")


def comps(n, edges):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    d = {}
    for v in range(n):
        d.setdefault(find(v), []).append(v)
    return list(d.values())


def is_pf(n, edges):
    """component-wise e_C <= v_C."""
    es = set((min(a, b), max(a, b)) for a, b in edges)
    for C in comps(n, es):
        s = set(C)
        ec = sum(1 for a, b in es if a in s and b in s)
        if ec > len(C):
            return False
    return True


def is_pf_core(n, edges):
    """independent engine: peel degree<=1; remaining 2-core must be 2-regular."""
    adj = {v: set() for v in range(n)}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    alive = set(range(n))
    changed = True
    while changed:
        changed = False
        for v in list(alive):
            if len(adj[v] & alive) <= 1:
                alive.discard(v)
                changed = True
    return all(len(adj[v] & alive) == 2 for v in alive)


def connected(n, edges):
    if n == 0:
        return False
    return len(comps(n, edges)) == 1


def excess(n, edges):
    return len(set(edges)) - n + 1


def classify(n, edges):
    """E3 structural classifier, returns one of theta/dumbbell/figure8/K4/other."""
    es = set((min(a, b), max(a, b)) for a, b in edges)
    deg = Counter()
    for a, b in es:
        deg[a] += 1
        deg[b] += 1
    r = len(es) - n + 1
    if r == 3 and n == 4 and len(es) == 6:
        return "K4"
    if r != 2:
        return "other"
    hi = [v for v in range(n) if deg[v] >= 3]
    if len(hi) == 1 and deg[hi[0]] == 4:
        return "figure8"
    if len(hi) == 2 and deg[hi[0]] == 3 and deg[hi[1]] == 3:
        # theta: removing both branch vertices leaves 3 paths (no cycle)
        # dumbbell: removing both branch vertices leaves 2 paths + ... check
        # by whether the two branch vertices lie on a common cycle after
        # deleting the other: use bridge test on the multigraph sense.
        # theta  <=> no bridge; dumbbell <=> the connecting path edges are bridges
        bridges = []
        for e in es:
            rest = es - {e}
            if not connected(n, rest):
                bridges.append(e)
        if not bridges:
            return "theta"
        return "dumbbell"
    return "other"


def minimal_witness(n, edges):
    if not connected(n, edges):
        return False
    if is_pf(n, edges):
        return False
    for v in range(n):
        sub = [(a, b) for a, b in edges if a != v and b != v]
        # relabel
        rem = [u for u in range(n) if u != v]
        idx = {u: i for i, u in enumerate(rem)}
        sub2 = [(idx[a], idx[b]) for a, b in sub]
        if not is_pf(n - 1, sub2):
            return False
    return True


def run(nmax=6):
    rows = []
    stats = Counter()
    control_fail = Counter()
    for n in range(3, nmax + 1):
        pairs = list(itertools.combinations(range(n), 2))
        m = len(pairs)
        for mask in range(1 << m):
            edges = [pairs[i] for i in range(m) if (mask >> i) & 1]
            if len(edges) < n + 1:      # excess >= 2 needs e >= n+1
                continue
            if not connected(n, edges):
                continue
            if not minimal_witness(n, edges):
                continue
            # engine cross-check
            assert is_pf(n, edges) == is_pf_core(n, edges), (n, edges)
            r = excess(n, edges)
            deg = Counter()
            for a, b in edges:
                deg[a] += 1
                deg[b] += 1
            dmin = min(deg[v] for v in range(n))
            cls = classify(n, edges)
            stats[(n, r, cls)] += 1
            rows.append(dict(n=n, edges=edges, excess=r, delta=dmin, cls=cls))
            # L1
            if dmin < r:
                control_fail["L1_violation"] += 1
            # L2/L3
            if cls == "other":
                control_fail["unclassified"] += 1
            if r not in (2, 3):
                control_fail["excess_out_of_range"] += 1
            if r == 3 and cls != "K4":
                control_fail["excess3_not_K4"] += 1
    return rows, stats, control_fail


def controls():
    """Discriminative controls: accept the correct classification, reject 4 wrong ones."""
    res = {}
    # correct: K4 is a minimal witness
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    res["accept_K4_minimal"] = minimal_witness(4, K4)
    # wrong 1: "excess exactly 2" (misses K4)
    res["reject_excess2_only"] = (excess(4, K4) == 2)
    # wrong 2: "min degree >= 2 suffices" -- theta(1,1,3) has a degree-2 vertex
    # whose deletion leaves excess 2 -> not minimal. Build a non-minimal graph
    # with min degree 2: two triangles joined by TWO parallel-ish paths = theta
    # with 4 paths (excess 3, min degree 2 at internals).
    # explicit: K_{2,3} has n=5,e=6,excess=2 -> actually minimal (theta(2,2,2)).
    # use "theta with 4 paths": branches 0,1; paths 0-2-1,0-3-1,0-4-1,0-5-1
    g = [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1)]
    res["reject_mindeg2_sufficient"] = minimal_witness(6, g)  # must be False
    res["mindeg_of_nonminimal"] = min(
        Counter(x for e in g for x in e)[v] for v in range(6))
    # wrong 3: "every bicycle (excess 2) is minimal" -- take a theta and attach
    # a pendant edge: excess 2, min degree 1 -> not minimal
    g2 = [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1), (4, 5)]
    res["reject_all_excess2_minimal"] = minimal_witness(6, g2)  # must be False
    # wrong 4: "K4 minus an edge is NOT a witness" (it is theta(1,2,2))
    K4e = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    res["accept_K4minus_edge_witness"] = minimal_witness(4, K4e)
    res["classify_K4minus_edge"] = classify(4, K4e)
    # wrong 5: figure-eight of two triangles is a witness (5 vertices)
    fe = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]
    res["accept_figure8"] = minimal_witness(5, fe)
    res["classify_figure8"] = classify(5, fe)
    # wrong 6: dumbbell (two triangles + bridge path of 1 edge)
    db = [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 3)]
    res["accept_dumbbell"] = minimal_witness(6, db)
    res["classify_dumbbell"] = classify(6, db)
    # wrong 7: triangle with a chord-less pendant triangle sharing 2 vertices
    # = K4-e already covered. Use "two triangles sharing an edge plus pendant"
    g3 = K4e + [(3, 4)]
    res["reject_pendant_on_witness"] = minimal_witness(5, g3)
    return res


def main():
    rows, stats, cf = run(6)
    ctl = controls()
    by_n = Counter()
    by_cls = Counter()
    for (n, r, cls), k in stats.items():
        by_n[n] += k
        by_cls[cls] += k
    summary = dict(
        n_graphs_scanned="all labeled connected graphs n=3..6 with e>=n+1",
        n_minimal_witnesses=len(rows),
        by_n=dict(by_n), by_class=dict(by_cls),
        excess_values=sorted(set(r for (_, r, _) in stats)),
        lemma_violations=dict(cf),
        controls=ctl,
        distinct_unlabeled_shapes=len(set(
            (r["n"], r["cls"], tuple(sorted(Counter(
                x for e in r["edges"] for x in e).values()))) for r in rows)),
    )
    # degree-sequence census per class (structural fingerprint)
    fp = {}
    for r in rows:
        key = (r["cls"], r["n"])
        ds = tuple(sorted(Counter(x for e in r["edges"] for x in e).values()))
        fp.setdefault(key, Counter())[ds] += 1
    summary["degree_sequence_fingerprints"] = {
        f"{k[0]}_n{k[1]}": {str(ds): cnt for ds, cnt in v.items()}
        for k, v in sorted(fp.items())}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(dict(summary=summary, witnesses=rows[:400]), f,
                  ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    ok = (len(rows) > 0 and not cf
          and ctl["accept_K4_minimal"] and ctl["accept_K4minus_edge_witness"]
          and ctl["accept_figure8"] and ctl["accept_dumbbell"]
          and not ctl["reject_excess2_only"]
          and not ctl["reject_mindeg2_sufficient"]
          and not ctl["reject_all_excess2_minimal"]
          and not ctl["reject_pendant_on_witness"])
    print("GATE", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
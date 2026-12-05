# -*- coding: utf-8 -*-
"""R2411-A queue-① calibration: short-bicycle census on ER graphs.

Enumerates induced bicycles (connected induced subgraphs with e=v+1, i.e.
cycle rank 2 = theta/figure-eight/barbell) of size <= B by DFS, dedup by
min-vertex canonical extension.  Reports s_min, W_{s_min}, size histogram.
Tests the rate-localization prediction j0 = s_min (when W_{s_min}>=2).
Only short witnesses are needed: j0=s_min and the first negative excursion
are governed by witnesses of size <= 2 s_min = O(log n).
"""
import io, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2407"))
from kleitman_shadow_bound import er_edges  # noqa

ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2411_short_bicycle_census.json")


def bicycles_upto(n, edges, B):
    adj = [set() for _ in range(n)]
    es = set()
    for (u, v) in edges:
        adj[u].add(v); adj[v].add(u)
        es.add((min(u, v), max(u, v)))
    found = {}
    # DFS connected induced subgraphs; canonical: only add vertex > root min
    def dfs(root, members, frontier, ecount):
        v = len(members)
        if v >= 3 and ecount == v + 1:
            key = tuple(sorted(members))
            found[key] = v
        if v >= B:
            return
        # extend by one frontier vertex (> root to dedup), update edge count
        cand = sorted(frontier)
        for x in cand:
            if x <= root:
                continue
            new_members = members | {x}
            # new edges = neighbors of x already in members
            add = sum(1 for y in adj[x] if y in members)
            new_e = ecount + add
            # prune: induced edges can't exceed v+1 for a bicycle target,
            # but allow up to v+1 (cycle rank<=2); skip if already >v+1
            if new_e > (v + 1) + 1:
                continue
            new_frontier = (frontier | adj[x]) - new_members
            dfs(root, new_members, new_frontier, new_e)
    for root in range(n):
        dfs(root, {root}, set(adj[root]), 0)
    hist = {}
    for key, v in found.items():
        hist[v] = hist.get(v, 0) + 1
    return hist


def main():
    res = {"instances": [], "summary": {}}
    B = 9
    cases = []
    for n in (20, 30, 40, 50, 66):
        for c0 in (3, 4):
            for s in (1, 2):
                cases.append((f"ER_n{n}_c{c0}_s{s}", n, c0,
                              er_edges(n, c0, 5000 * n + 37 * s)))
    ge2 = tot = 0
    for name, n, c0, edges in cases:
        hist = bicycles_upto(n, edges, B)
        if not hist:
            smin = None; wsmin = 0
        else:
            smin = min(hist)
            wsmin = hist[smin]
        pred_j0 = smin if (smin is not None and wsmin >= 2) else None
        rec = {"name": name, "n": n, "c": c0, "B": B,
               "size_hist": {str(k): v for k, v in sorted(hist.items())},
               "s_min": smin, "W_smin": wsmin,
               "total_bicycles_upto_B": sum(hist.values()),
               "predict_j0_eq_smin": pred_j0}
        res["instances"].append(rec)
        if smin is not None:
            tot += 1
            ge2 += (wsmin >= 2)
    res["summary"] = {"instances_with_witness": tot,
                      "W_smin_ge2": ge2,
                      "fraction_j0_eq_smin": (ge2 / tot if tot else None),
                      "B": B}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    io.open(OUT, "w", encoding="utf-8", newline="\n").write(
        json.dumps(res, ensure_ascii=False, indent=1))
    print(json.dumps(res["summary"], ensure_ascii=False))
    for r in res["instances"]:
        print(r["name"], "s_min", r["s_min"], "W_smin", r["W_smin"],
              "total", r["total_bicycles_upto_B"], "hist", r["size_hist"])


if __name__ == "__main__":
    main()
# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er


def main():
    rng = np.random.default_rng(24723)
    n = 3200
    edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
    lp, x = ownership_x(n, u, v)
    F = set(np.flatnonzero(x >= 1 - 1e-7).tolist())
    P = set(np.flatnonzero((x > 1e-7) & (x < 1 - 1e-7)).tolist())
    G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges.tolist())
    H = G.subgraph(P)
    comps = list(nx.connected_components(H))
    stats = {
        "n": n, "lp": lp, "F": len(F), "P": len(P),
        "sum_x_P": float(sum(x[list(P)])),
        "edges_P": H.number_of_edges(),
        "avgdeg_P": 2 * H.number_of_edges() / len(P),
        "components_P": len(comps),
        "largest_P": max((len(c) for c in comps), default=0),
        "cycle_rank_P": H.number_of_edges() - H.number_of_nodes() + len(comps),
        "x_P_quantiles": np.quantile(x[list(P)], [0, .1, .25, .5, .75, .9, 1]).tolist(),
    }
    # Reproduce descending extension with DSU and record charges.
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(int(b)); adj[b].append(int(a))
    parent = list(range(n)); size = [1] * n; excess = [-1] * n; kept = np.zeros(n, dtype=bool)
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for vv in F:
        vv = int(vv); kept[vv] = True; roots = [find(w) for w in adj[vv] if kept[w]]
        for q in set(roots):
            a, b = find(vv), q
            if a == b: continue
            if size[a] < size[b]: a, b = b, a
            parent[b] = a; size[a] += size[b]; excess[a] += excess[b]
        excess[find(vv)] += len(roots)
    rejected = []; added_deficit = 0.0
    for vv in sorted(P, key=lambda z: -x[z]):
        vv = int(vv); roots = [find(w) for w in adj[vv] if kept[w]]
        r = len(roots); uniq = set(roots); z = sum(excess[q] == 0 for q in uniq)
        if r - len(uniq) + z <= 1:
            kept[vv] = True; added_deficit += 1 - x[vv]
            for q in uniq:
                a, b = find(vv), q
                if a == b: continue
                if size[a] < size[b]: a, b = b, a
                parent[b] = a; size[a] += size[b]; excess[a] += excess[b]
            excess[find(vv)] += r
        else:
            rejected.append(vv)
    R = set(rejected)
    HR = G.subgraph(R)
    stats.update({
        "added": len(P) - len(R), "rejected": len(R),
        "rejected_x_sum": float(sum(x[list(R)])),
        "added_deficit": added_deficit,
        "loss": float(sum(x[list(P)]) - (len(P) - len(R))),
        "edges_rejected": HR.number_of_edges(),
        "components_rejected": nx.number_connected_components(HR),
        "rejected_x_quantiles": np.quantile(x[list(R)], [0, .1, .25, .5, .75, .9, 1]).tolist() if R else [],
    })
    p = ROOT / "decycling_results/finiten/r2472_lp_residual_structure.json"
    p.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(json.dumps(stats), flush=True)


if __name__ == "__main__":
    main()

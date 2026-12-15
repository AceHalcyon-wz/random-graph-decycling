# -*- coding: utf-8 -*-
"""Static block-degree threshold plus exact block cycle-rank potential."""
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2471.core_rank_threshold import sample_er, core_decomp
from research.r2471.block_potential_greedy import potential


def main():
    rng = np.random.default_rng(24711)
    out = []
    for n in (4000, 12000, 30000):
        for c in (3.0, 4.0):
            edges = sample_er(n, c, rng)
            core, cdeg, adj = core_decomp(n, edges)
            G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges.tolist())
            row = {"n": n, "c": c, "core": int(len(core)), "thresholds": []}
            for L in range(3, 13):
                S = {int(v) for v in core if cdeg[v] >= L}
                H = G.copy(); H.remove_nodes_from(S)
                phi = potential(H)
                row["thresholds"].append({"L": L, "high": len(S), "phi": phi,
                                          "E0_bound": len(S) + phi,
                                          "E0_frac": (len(S) + phi) / n})
            out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2471_block_threshold.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()

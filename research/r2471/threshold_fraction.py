# -*- coding: utf-8 -*-
"""Fractional degree-threshold optimization for the block/rank upper bound."""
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
    rng = np.random.default_rng(24713)
    out = []
    for n in (12000, 30000):
        c = 3.0
        edges = sample_er(n, c, rng)
        core, cdeg, adj = core_decomp(n, edges)
        G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges.tolist())
        row = {"n": n, "core": int(len(core)), "scan": []}
        for L in (4, 5, 6, 7):
            high = {int(v) for v in core if cdeg[v] >= L + 1}
            mid = [int(v) for v in core if cdeg[v] == L]
            rng.shuffle(mid)
            for t in np.linspace(0, 1, 11):
                S = high | set(mid[:int(round(t * len(mid)))])
                H = G.copy(); H.remove_nodes_from(S)
                phi = potential(H)
                row["scan"].append({"L": L, "t": float(t), "deleted": len(S),
                                    "phi": phi, "bound": len(S) + phi,
                                    "frac": (len(S) + phi) / n})
        out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2471_threshold_fraction.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()

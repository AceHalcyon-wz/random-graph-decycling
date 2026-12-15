# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast


def main():
    bad = []
    checked = 0
    for n in range(4, 8):
        pairs = [(i,j) for i in range(n) for j in range(i+1,n)]
        for em in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if em >> i & 1]
            if len(edges) * 2 >= 3 * n:
                continue
            G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
            if not nx.is_connected(G) or min(dict(G.degree()).values()) < 2:
                continue
            e0 = e0_fast(n, edges)
            checked += 1
            if e0 >= 2:
                bad.append({"n":n,"edges":edges,"m":len(edges),"e0":e0})
                break
        if bad:
            break
    if not bad:
        rng = np.random.default_rng(24733)
        for n in (8, 9, 10, 12):
            for rep in range(2000):
                p = float(rng.uniform(0.2, 0.45))
                G = nx.gnp_random_graph(n, p, seed=int(rng.integers(1 << 30)))
                edges = list(G.edges())
                if len(edges) * 2 >= 3 * n:
                    continue
                if not nx.is_connected(G) or min(dict(G.degree()).values()) < 2:
                    continue
                e0 = e0_fast(n, edges)
                checked += 1
                if e0 >= 2:
                    bad.append({"n":n,"edges":edges,"m":len(edges),"e0":e0})
                    break
            if bad:
                break
    out = {"checked":checked,"bad":bad}
    p = ROOT / "decycling_results/finiten/r2472_subthreshold_core_gap.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__ == "__main__":
    main()

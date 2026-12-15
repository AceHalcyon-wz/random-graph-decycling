# -*- coding: utf-8 -*-
import json
import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er
from research.r2471.test_avgdeg_bound import e0_fast

H_EDGES = [(0,2),(0,7),(1,3),(1,4),(1,6),(2,6),(3,5),(3,8),(4,5),(4,7),(5,8),(6,8)]


def main():
    rng = np.random.default_rng(24736)
    out = []
    for n in (200, 400):
        edges = sample_er(n,3.0,rng); u,v = edges[:,0],edges[:,1]
        lp,x = ownership_x(n,u,v)
        G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges.tolist())
        H = nx.Graph(); H.add_nodes_from(range(9)); H.add_edges_from(H_EDGES)
        gm = nx.algorithms.isomorphism.GraphMatcher(G,H)
        best = (-1,None,None)
        count = 0; t0=time.time()
        for mapping in gm.subgraph_monomorphisms_iter():
            count += 1
            image = set(mapping.values())
            sx = float(sum(x[i] for i in image))
            if sx > best[0]:
                best = (sx,image,mapping)
            if sx > 7 + 1e-7 or count >= 2000000:
                break
        row = {"n":n,"lp":lp,"embeddings_checked":count,"best_sum":best[0],
               "image":None if best[1] is None else sorted(best[1]),
               "mapping":best[2],"sec":time.time()-t0,
               "H_e0":e0_fast(9,H_EDGES)}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2472_delta3_pattern_search.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__ == "__main__":
    main()

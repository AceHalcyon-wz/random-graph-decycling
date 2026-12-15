# -*- coding: utf-8 -*-
"""Exhaustive atlas gate for the cactus deletion DP."""
import json
import sys
from pathlib import Path

import networkx as nx

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast
from research.r2475.cactus_dp import cactus_dp


def is_cactus(G):
    for B in nx.biconnected_components(G):
        H=G.subgraph(B)
        if H.number_of_edges() not in (H.number_of_nodes()-1,H.number_of_nodes()):
            return False
    return True


def main():
    checked=0; bad=[]
    for G in nx.graph_atlas_g():
        if G.number_of_nodes()==0 or not nx.is_connected(G) or not is_cactus(G): continue
        n=G.number_of_nodes(); edges=list(G.edges())
        exact=e0_fast(n,edges); dp=cactus_dp(G); checked+=1
        if exact!=dp:
            bad.append({"n":n,"edges":edges,"exact":exact,"dp":dp}); break
    out={"checked":checked,"bad":bad}
    p=ROOT/"decycling_results/finiten/r2475_cactus_exhaustive_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)
    assert not bad


if __name__=="__main__":
    main()

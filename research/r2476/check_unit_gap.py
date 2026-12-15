# -*- coding: utf-8 -*-
"""Test the unit-gap conjecture for the submodular retention bound."""
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast
from research.r2476.submodular_retention_small import stats


def main():
    bad=[]; checked=0; maxgap=0
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or not nx.is_connected(G): continue
        edges=list(G.edges()); E0=e0_fast(n,edges)
        best=10**9
        for mask in range(1<<n):
            F,_=stats(n,edges,mask)
            if F<best: best=F
        gap=best-E0; maxgap=max(maxgap,gap); checked+=1
        if gap>1+1e-9:
            bad.append({"n":n,"edges":edges,"E0":E0,"minF":best,"gap":gap}); break
    out={"checked":checked,"max_gap":maxgap,"bad":bad}
    p=ROOT/"decycling_results/finiten/r2476_unit_gap_atlas.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)
    assert not bad


if __name__=="__main__": main()

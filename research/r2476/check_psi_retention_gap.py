# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast
from research.r2476.check_psi_submodularity import psi

def main():
    checked=0; bad=[]; maxgap=0
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or not nx.is_connected(G): continue
        edges=list(G.edges()); E0=e0_fast(n,edges)
        best=min(n-m.bit_count()+psi(n,edges,m) for m in range(1<<n))
        gap=best-E0; maxgap=max(maxgap,gap); checked+=1
        if gap>1: bad.append({"n":n,"edges":edges,"E0":E0,"best":best,"gap":gap})
    out={"checked":checked,"max_gap":maxgap,"bad":bad[:5]}
    p=ROOT/"decycling_results/finiten/r2476_psi_retention_gap.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)

if __name__=="__main__": main()

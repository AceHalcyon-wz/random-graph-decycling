# -*- coding: utf-8 -*-
"""Exact atlas test for excess-cycle submodularity."""
import json
import sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2476.check_psi_submodularity import psi

def main():
    checked=0; pairs=0; bad=[]
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or not nx.is_connected(G): continue
        edges=list(G.edges()); vals=[psi(n,edges,m) for m in range(1<<n)]
        for a in range(1<<n):
            for b in range(1<<n):
                pairs+=1
                if vals[a]+vals[b]>vals[a|b]+vals[a&b]:
                    bad.append({"n":n,"edges":edges,"a":a,"b":b,
                                "lhs":vals[a]+vals[b],"rhs":vals[a|b]+vals[a&b]}); break
            if bad: break
        if bad: break
        checked+=1
    out={"connected_graphs":checked,"subset_pairs":pairs,"bad":bad}
    p=ROOT/"decycling_results/finiten/r2476_psi_submodularity_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)
    assert not bad

if __name__=="__main__": main()

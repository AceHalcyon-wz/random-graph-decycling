# -*- coding: utf-8 -*-
"""Exact atlas gate for submodular retention and unit-gap controls."""
import json
import sys
from fractions import Fraction
from pathlib import Path

import networkx as nx

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2471.test_avgdeg_bound import e0_fast
from research.r2476.submodular_retention_small import stats


def main():
    checked=0; pairs=0; bad=[]; gap_bad=[]; maxgap=Fraction(0)
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or not nx.is_connected(G): continue
        edges=list(G.edges())
        vals=[]
        for mask in range(1<<n):
            F,R=stats(n,edges,mask)
            vals.append(Fraction(F).limit_denominator(2))
        for a in range(1<<n):
            for b in range(1<<n):
                pairs+=1
                if vals[a]+vals[b] < vals[a|b]+vals[a&b]:
                    bad.append({"n":n,"edges":edges,"a":a,"b":b}); break
            if bad: break
        if bad: break
        E0=e0_fast(n,edges); best=min(vals); gap=best-E0; maxgap=max(maxgap,gap); checked+=1
        if gap>1: gap_bad.append({"n":n,"edges":edges,"E0":E0,"minF":str(best),"gap":str(gap)})
    # Explicit non-submodularity of the component-floor rho.
    ctrl_edges=[(0,1),(0,2),(0,3),(0,4),(1,2),(3,4)]
    ctrl_vals=[stats(5,ctrl_edges,m)[1] for m in range(1<<5)]
    a,b=23,30
    rho_diff=ctrl_vals[a]+ctrl_vals[b]-ctrl_vals[a|b]-ctrl_vals[a&b]
    out={"connected_graphs":checked,"subset_pairs":pairs,"submodularity_failures":bad,
         "unit_gap_failures":gap_bad,"max_unit_gap":str(maxgap),
         "rho_control":{"edges":ctrl_edges,"a":a,"b":b,"difference":rho_diff}}
    p=ROOT/"decycling_results/finiten/r2476_submodular_retention_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)
    assert not bad and not gap_bad and rho_diff>0


if __name__=="__main__": main()

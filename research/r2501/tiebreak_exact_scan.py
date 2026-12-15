# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2501.tiebreak_connected_gadgets import extrema

def main():
    bad=[]; maxratio=0.0; total=0
    for n in range(7,12):
        for p in (0.25,0.35,0.45,0.55,0.65):
            for seed in range(30):
                G=nx.gnp_random_graph(n,p,seed=3000*n+seed)
                if not nx.is_connected(G): continue
                total+=1; (lo,hi),_=extrema(G); spread=hi-lo; delta=max(dict(G.degree()).values())
                if delta and spread/delta>maxratio: maxratio=spread/delta
                if spread>delta: bad.append({"n":n,"p":p,"seed":seed,"edges":list(G.edges()),"min":lo,"max":hi,"delta":delta})
    out={"graphs":total,"max_spread_over_delta":maxratio,"counterexamples":len(bad),"examples":bad[:5]}
    p=ROOT/"decycling_results/finiten/r2501_tiebreak_exact_scan.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

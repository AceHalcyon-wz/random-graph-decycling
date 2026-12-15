# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2501.tiebreak_probe import deletions

def main():
    bad=[]; maxratio=0.0; total=0
    for n in range(8,13):
        for p in (0.2,0.3,0.4,0.5,0.6,0.7):
            for seed in range(30):
                G=nx.gnp_random_graph(n,p,seed=2000*n+seed); total+=1
                vals=[deletions(G,m,seed) for m in ("min","max","random")]; spread=max(vals)-min(vals); delta=max(dict(G.degree()).values())
                if delta and spread/delta>maxratio: maxratio=spread/delta
                if spread>delta: bad.append({"n":n,"p":p,"seed":seed,"edges":list(G.edges()),"vals":vals,"delta":delta})
    out={"graphs":total,"max_spread_over_delta":maxratio,"counterexamples":len(bad),"examples":bad[:5]}
    p=ROOT/"decycling_results/finiten/r2501_tiebreak_delta_scan.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

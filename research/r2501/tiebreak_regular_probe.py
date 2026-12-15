# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2501.tiebreak_probe import deletions

def main():
    rows=[]
    for n in (20,50,100):
        for d in (3,4,5):
            if n*d%2: continue
            for seed in (1,2,3):
                G=nx.random_regular_graph(d,n,seed=seed)
                vals={m:deletions(G,m,seed) for m in ("min","max","random")}
                rows.append({"n":n,"d":d,"seed":seed,**vals,"spread":max(vals.values())-min(vals.values())})
    p=ROOT/"decycling_results/finiten/r2501_tiebreak_regular_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()

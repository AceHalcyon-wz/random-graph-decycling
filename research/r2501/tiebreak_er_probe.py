# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2501.tiebreak_probe import deletions
from research.finiten.lp_load_field import sample_er

def main():
    rows=[]
    for n in (1000,5000,20000):
        for seed in (1,2,3):
            u,v=sample_er(n,3.0,seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
            vals={m:deletions(G,m,seed) for m in ("min","max","random")}
            rows.append({"n":n,"seed":seed,**vals,"spread":max(vals.values())-min(vals.values())})
    p=ROOT/"decycling_results/finiten/r2501_tiebreak_er_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()

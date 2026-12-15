# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2500.spectral_deletion_probe import spectral_deletions,degree_deletions

def main():
    rng=np.random.default_rng(0) if False else None
    bad=[]; wins=0; ties=0; total=0
    for n in range(7,13):
        for p in (0.2,0.3,0.4,0.5,0.6,0.7):
            for seed in range(20):
                G=nx.gnp_random_graph(n,p,seed=1000*n+seed)
                d=degree_deletions(G); s=spectral_deletions(G,seed,"norm"); total+=1
                if s<d: wins+=1
                elif s==d: ties+=1
                else: bad.append({"n":n,"p":p,"seed":seed,"edges":list(G.edges()),"spectral":s,"degree":d})
    out={"graphs":total,"wins":wins,"ties":ties,"losses":len(bad),"examples":bad[:5]}
    p=ROOT/"decycling_results/finiten/r2500_spectral_dominance_scan.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

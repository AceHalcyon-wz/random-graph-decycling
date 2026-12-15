# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2500.spectral_deletion_probe import spectral_deletions,degree_deletions

def main():
    bad=[]; total=0; ties=0; wins=0
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or n>6: continue
        total+=1; d=degree_deletions(G); s=spectral_deletions(G,0,"norm")
        if s<d: wins+=1
        elif s==d: ties+=1
        else: bad.append({"n":n,"edges":list(G.edges()),"spectral":s,"degree":d})
    out={"graphs":total,"spectral_wins":wins,"ties":ties,"losses":len(bad),"examples":bad[:10]}
    p=ROOT/"decycling_results/finiten/r2500_spectral_atlas.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

# -*- coding: utf-8 -*-
"""One R2497 probe: does ownership LP depend only on the degree sequence?"""
import json, sys
from collections import defaultdict
from pathlib import Path
import networkx as nx
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import load_form_lp


def exact_k(G):
    n=G.number_of_nodes(); best=0
    for mask in range(1<<n):
        H=G.subgraph([v for v in range(n) if (mask>>v)&1])
        ok=True
        for C in nx.connected_components(H):
            if H.subgraph(C).number_of_edges()>len(C): ok=False; break
        if ok: best=max(best,mask.bit_count())
    return best


def main():
    groups=defaultdict(list)
    for G in nx.graph_atlas_g():
        n=G.number_of_nodes()
        if n==0 or n>6: continue
        edges=list(G.edges()); u=np.array([a for a,b in edges],dtype=int); v=np.array([b for a,b in edges],dtype=int)
        lp=load_form_lp(n,u,v)[0]
        key=tuple(sorted(dict(G.degree()).values()))
        groups[key].append((lp,n,G.number_of_edges(),nx.number_connected_components(G),G))
    bad=[]
    for key,rows in groups.items():
        vals=[r[0] for r in rows]
        if max(vals)-min(vals)>1e-7:
            rows=sorted(rows,key=lambda r:r[0]); bad.append((key,rows[0][:4],rows[-1][:4],list(rows[0][4].edges()),list(rows[-1][4].edges())))
    out={"graphs":sum(len(v) for v in groups.values()),"degree_sequences":len(groups),
         "non_determined_sequences":len(bad),
         "examples":[{"degrees":k,"low":lo,"high":hi,"low_edges":le,"high_edges":he} for k,lo,hi,le,he in bad[:10]]}
    p=ROOT/"decycling_results/finiten/r2497_degree_sequence_probe.json"
    p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)

if __name__=="__main__": main()

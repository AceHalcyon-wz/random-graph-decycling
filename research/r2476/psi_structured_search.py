# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path
import networkx as nx
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2476.check_psi_submodularity import psi

def check(G):
 n=G.number_of_nodes(); edges=list(G.edges()); vals=[psi(n,edges,m) for m in range(1<<n)]; masks=np.arange(1<<n,dtype=np.int32); best=0; pair=None
 for a in range(1<<n):
  d=vals[a]+np.array(vals)-np.array(vals)[a|masks]-np.array(vals)[a&masks]
  j=int(d.argmax())
  if d[j]>best: best=int(d[j]); pair=(a,j)
 return best,pair

rows=[]
for m in range(3,7):
 for n in range(m,7):
  G=nx.complete_bipartite_graph(m,n)
  if G.number_of_nodes()>12: continue
  b,p=check(G); rows.append({"family":"Kmn","m":m,"n":n,"N":G.number_of_nodes(),"best":b,"pair":p}); print(rows[-1],flush=True)
  if b: break
 if rows[-1]["best"]: break
for q in range(3,6):
 for s in range(2,5):
  G=nx.complete_multipartite_graph(*([s]*q))
  if G.number_of_nodes()>12: continue
  b,p=check(G); rows.append({"family":"multipartite","q":q,"s":s,"N":G.number_of_nodes(),"best":b,"pair":p}); print(rows[-1],flush=True)
  if b: break
 if rows[-1]["best"]: break
p=ROOT/"decycling_results/finiten/r2476_psi_structured_search.json"; p.write_text(json.dumps(rows,indent=2),encoding="utf-8")

# -*- coding: utf-8 -*-
"""One R2504 probe: scaled spectral range and neighbor-law Lipschitz constants."""
import json, sys, time
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er
K=60

def law(C,v):
    nb=np.array([C.degree(int(u)) for u in C.neighbors(v)],int); a=np.bincount(nb,minlength=K+1)[:K+1].astype(float); return a/a.sum()
def tv(a,b): return 0.5*float(np.abs(a-b).sum())

def probe(G,seed=0):
    rng=np.random.default_rng(seed); H=G.copy(); prev_nodes=None; prev_v=None; rows=[]
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        nodes=list(C.nodes()); idx={v:i for i,v in enumerate(nodes)}; n=len(nodes); rr=[]; cc=[]
        for a,b in C.edges(): i,j=idx[a],idx[b]; rr += [i,j]; cc += [j,i]
        A=csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(n,n)); deg=np.asarray(A.sum(axis=1)).ravel(); z=1/np.sqrt(np.maximum(deg,1)); A=csr_matrix(A.multiply(z[:,None]).multiply(z[None,:]))
        if prev_v is None: v=rng.random(n)+.1
        else:
            mp=dict(zip(prev_nodes,prev_v)); v=np.array([mp.get(x,0.1) for x in nodes])+1e-6
        v=v/np.linalg.norm(v)
        for _ in range(40):
            w=A@v+v; nv=np.linalg.norm(w)
            if nv==0: break
            v=w/nv
        cand=np.flatnonzero(deg==deg.max()); laws=[law(C,nodes[i]) for i in cand]; scores=np.abs(v[cand]); D=int(deg.max())
        rng_score=float(scores.max()-scores.min()); lips=[]
        for i in range(len(cand)):
            for j in range(i+1,len(cand)):
                denom=tv(laws[i],laws[j])
                if denom>1e-12: lips.append(abs(float(scores[i]-scores[j]))/denom)
        L=float(max(lips)) if lips else 0.0
        rows.append({"n":n,"D":D,"range":rng_score,"L":L,"scaled_range":rng_score*np.sqrt(n*D),"scaled_L":L*np.sqrt(n/D)})
        H.remove_node(nodes[int(np.argmax(np.abs(v)))]); prev_nodes=nodes; prev_v=v
    return {"steps":len(rows),"mean_scaled_range":float(np.mean([r["scaled_range"] for r in rows])),
            "max_scaled_range":float(np.max([r["scaled_range"] for r in rows])),
            "mean_scaled_L":float(np.mean([r["scaled_L"] for r in rows])),
            "max_scaled_L":float(np.max([r["scaled_L"] for r in rows]))}

def main():
    out=[]
    for n in (1000,5000,10000):
        u,v=sample_er(n,3.0,1); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist())); t=time.time(); out.append({"n":n,**probe(G,1),"sec":time.time()-t})
    p=ROOT/"decycling_results/finiten/r2504_spectral_scale_condition.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

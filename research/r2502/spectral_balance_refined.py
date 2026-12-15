# -*- coding: utf-8 -*-
"""Refined R2502 probe: spectral selection versus max-degree candidate balance."""
import json, sys, time
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er
K=60

def tv_for(C,vertex,deg,p):
    nb=np.array([C.degree(int(u)) for u in C.neighbors(vertex)],int)
    nu=np.bincount(nb,minlength=K+1)[:K+1].astype(float); nu/=nu.sum()
    return 0.5*float(np.abs(nu-p).sum())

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
        for _ in range(30):
            w=A@v+v; nv=np.linalg.norm(w)
            if nv==0: break
            v=w/nv
        pos=int(np.argmax(np.abs(v))); vertex=nodes[pos]
        mu=np.bincount(deg.astype(int),minlength=K+1)[:K+1].astype(float); mu/=mu.sum(); p=np.arange(K+1)*mu; p/=p.sum()
        cand=np.flatnonzero(deg==deg.max()); ctv=[tv_for(C,nodes[i],deg,p) for i in cand]
        rows.append({"spectral":tv_for(C,vertex,deg,p),"candidate_mean":float(np.mean(ctv)),"candidate_min":float(np.min(ctv)),"candidate_max":float(np.max(ctv)),"candidates":len(cand),"degree":int(deg[pos])})
        H.remove_node(vertex); prev_nodes=nodes; prev_v=v
    return {"steps":len(rows),"mean_spectral_tv":float(np.mean([r["spectral"] for r in rows])),
            "mean_candidate_tv":float(np.mean([r["candidate_mean"] for r in rows])),
            "mean_bias":float(np.mean([r["spectral"]-r["candidate_mean"] for r in rows])),
            "weighted_bias":float(sum((r["spectral"]-r["candidate_mean"])*r["degree"] for r in rows)/sum(r["degree"] for r in rows)),
            "mean_candidates":float(np.mean([r["candidates"] for r in rows]))}

def main():
    out=[]
    for n in (1000,5000,10000):
        u,v=sample_er(n,3.0,1); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist())); t=time.time(); out.append({"n":n,**probe(G,1),"sec":time.time()-t})
    p=ROOT/"decycling_results/finiten/r2502_spectral_balance_refined.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

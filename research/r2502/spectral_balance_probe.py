# -*- coding: utf-8 -*-
"""One R2502 probe: neighbor-degree balance of spectral max-degree deletion."""
import json, sys, time
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er
K=60

def spectral_balance(G,seed=0):
    rng=np.random.default_rng(seed); H=G.copy(); prev_nodes=None; prev_v=None; tvs=[]; inv=0
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        nodes=list(C.nodes()); idx={v:i for i,v in enumerate(nodes)}; n=len(nodes); rows=[]; cols=[]
        for a,b in C.edges(): i,j=idx[a],idx[b]; rows += [i,j]; cols += [j,i]
        A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,n)); deg=np.asarray(A.sum(axis=1)).ravel(); z=1/np.sqrt(np.maximum(deg,1)); A=csr_matrix(A.multiply(z[:,None]).multiply(z[None,:]))
        if prev_v is None: v=rng.random(n)+.1
        else:
            mp=dict(zip(prev_nodes,prev_v)); v=np.array([mp.get(x,0.1) for x in nodes])+1e-6
        v=v/np.linalg.norm(v)
        for _ in range(30):
            w=A@v+v; nv=np.linalg.norm(w)
            if nv==0: break
            v=w/nv
        pos=int(np.argmax(np.abs(v))); vertex=nodes[pos]; d=int(deg[pos])
        if d<int(deg.max()): inv+=1
        # Empirical neighbor-degree law versus current excess-degree law.
        mu=np.bincount(deg.astype(int),minlength=K+1)[:K+1].astype(float); mu/=mu.sum()
        p=np.arange(K+1)*mu; p/=p.sum()
        nbdeg=np.array([C.degree(int(u)) for u in C.neighbors(vertex)],int)
        nu=np.bincount(nbdeg,minlength=K+1)[:K+1].astype(float); nu/=nu.sum()
        tvs.append(0.5*float(np.abs(nu-p).sum()))
        H.remove_node(vertex); prev_nodes=nodes; prev_v=v
    return {"steps":len(tvs),"inversions":inv,"mean_tv":float(np.mean(tvs)),"max_tv":float(np.max(tvs)),
            "first_50_mean_tv":float(np.mean(tvs[:50])),"last_50_mean_tv":float(np.mean(tvs[-50:]))}

def main():
    rows=[]
    for n in (1000,5000,10000):
        u,v=sample_er(n,3.0,1); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
        t=time.time(); rows.append({"n":n,**spectral_balance(G,1),"sec":time.time()-t})
    p=ROOT/"decycling_results/finiten/r2502_spectral_balance_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()

# -*- coding: utf-8 -*-
import json, sys, time
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er
from research.r2501.spectral_scale_probe import degree_deletions

def spectral_inv(G,seed=0):
    rng=np.random.default_rng(seed); H=G.copy(); deleted=0; inversions=0; prev_nodes=None; prev_v=None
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
        pos=int(np.argmax(np.abs(v)))
        if deg[pos] < deg.max(): inversions+=1
        H.remove_node(nodes[pos]); deleted+=1; prev_nodes=nodes; prev_v=v
    return deleted,inversions

def main():
    rows=[]
    for n in (5000,10000):
        u,v=sample_er(n,3.0,1); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
        t=time.time(); d=degree_deletions(G); s,inv=spectral_inv(G,1)
        rows.append({"n":n,"spectral":s,"degree":d,"gain":d-s,"inversions":inv,"sec":time.time()-t})
    p=ROOT/"decycling_results/finiten/r2501_spectral_inversion_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()

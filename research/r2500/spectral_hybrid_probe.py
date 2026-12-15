# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er

def hybrid(G,k,seed=0):
    rng=np.random.default_rng(seed); H=G.copy(); deleted=0; spectral_steps=0
    while True:
        C=nx.k_core(H,2)
        if C.number_of_nodes()==0: break
        if spectral_steps<k:
            nodes=list(C.nodes()); idx={v:i for i,v in enumerate(nodes)}; n=len(nodes)
            rows=[]; cols=[]
            for a,b in C.edges(): i,j=idx[a],idx[b]; rows += [i,j]; cols += [j,i]
            A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,n))
            deg=np.asarray(A.sum(axis=1)).ravel(); d=1/np.sqrt(np.maximum(deg,1)); A=csr_matrix(A.multiply(d[:,None]).multiply(d[None,:]))
            v=rng.random(n)+0.1
            for _ in range(60):
                w=A@v+v; nv=np.linalg.norm(w)
                if nv==0: break
                v=w/nv
            pos=int(np.argmax(np.abs(v))); H.remove_node(nodes[pos]); spectral_steps+=1
        else:
            v=max(C.nodes(),key=lambda x:C.degree(x)); H.remove_node(v)
        deleted+=1
    return deleted

def main():
    rows=[]
    for n in (1000,2000):
        for seed in (1,2):
            u,v=sample_er(n,3.0,seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
            for k in (0,1,2,5,10,20,50,100):
                d=hybrid(G,k,seed); rows.append({"n":n,"seed":seed,"k":k,"deleted":d,"density":d/n})
    p=ROOT/"decycling_results/finiten/r2500_spectral_hybrid_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()

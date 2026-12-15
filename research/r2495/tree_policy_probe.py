# -*- coding: utf-8 -*-
"""Policy iteration for the infinite cubic-tree load-field message."""
import json, time
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT=Path(__file__).resolve().parents[2]


def solve(N=121,max_iter=100):
    grid=np.linspace(0.0,1.0,N); mid=N//2
    iy=np.full(N,mid,dtype=int); iz=np.full(N,mid,dtype=int)
    t0=time.time()
    for it in range(max_iter):
        rows=[]; cols=[]; vals=[]; rhs=np.zeros(N)
        for i,x in enumerate(grid):
            y=grid[iy[i]]; z=grid[iz[i]]
            pen=max(0.0,1.0+max(x,y,z)-x-y-z)
            rhs[i]=y+z+pen-1.0
            rows.append(i); cols.append(i); vals.append(1.0)
            rows.append(i); cols.append(iy[i]); vals.append(-1.0)
            rows.append(i); cols.append(iz[i]); vals.append(-1.0)
        M=coo_matrix((vals,(rows,cols)),shape=(N,N)).tocsr()
        G=spsolve(M,rhs)
        Y=grid[:,None]; Z=grid[None,:]
        child=G[:,None]+G[None,:]+Y+Z
        newy=np.empty(N,dtype=int); newz=np.empty(N,dtype=int); changed=0
        for i,x in enumerate(grid):
            pen=np.maximum(0.0,1.0+np.maximum(np.maximum(x,Y),Z)-x-Y-Z)
            cost=child+pen-1.0
            k=int(np.argmin(cost)); a,b=np.unravel_index(k,cost.shape)
            newy[i]=a; newz[i]=b
            if a!=iy[i] or b!=iz[i]: changed+=1
        iy,iz=newy,newz
        if changed==0: break
    # Root with three children.
    A=grid[:,None,None]; B=grid[None,:,None]; C=grid[None,None,:]
    child=G[:,None,None]+G[None,:,None]+G[None,None,:]+A+B+C
    pen=np.maximum(0.0,1.0+np.maximum(np.maximum(A,B),C)-A-B-C)
    root=float(np.min(child+pen))-1.0
    return {"N":N,"iterations":it+1,"changed_last":changed,"root_excess":root,
            "cost_density":1.0+root,"regular_LP":0.75,"benefit":-root,
            "G_min":float(G.min()),"G_max":float(G.max()),"sec":time.time()-t0,
            "policy_y_unique":int(len(np.unique(iy))),"policy_z_unique":int(len(np.unique(iz)))}


if __name__=="__main__":
    out=solve()
    p=ROOT/"decycling_results/finiten/r2495_tree_policy_probe.json"
    p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)

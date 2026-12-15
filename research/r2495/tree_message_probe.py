# -*- coding: utf-8 -*-
"""One R2495 probe: infinite regular-tree load-field message fixed point."""
import json, sys, time
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]


def regular_tree(d,N=100,iters=200,tol=1e-11,init=0.0):
    grid=np.linspace(0.0,1.0,N)
    G=np.full(N,init)
    t0=time.time()
    for it in range(iters):
        if d==3:
            Y=grid[:,None]; Z=grid[None,:]
            child=G[:,None]+G[None,:]+Y+Z
            new=np.empty(N)
            for i,x in enumerate(grid):
                pen=np.maximum(0.0,1.0+np.maximum(np.maximum(x,Y),Z)-x-Y-Z)
                new[i]=np.min(child+pen)-1.0
        elif d==4:
            Y=grid[:,None,None]; Z=grid[None,:,None]; W=grid[None,None,:]
            child=G[:,None,None]+G[None,:,None]+G[None,None,:]+Y+Z+W
            new=np.empty(N)
            for i,x in enumerate(grid):
                pen=np.maximum(0.0,1.0+np.maximum(np.maximum(x,Y),np.maximum(Z,W))-x-Y-Z-W)
                new[i]=np.min(child+pen)-1.0
        else:
            raise ValueError("only d=3,4 in this probe")
        diff=float(np.max(np.abs(new-G)))
        G=new
        if diff<tol: break
    # Root has d children and no parent edge.
    if d==3:
        Y=grid[:,None,None]; Z=grid[None,:,None]; W=grid[None,None,:]
        child=G[:,None,None]+G[None,:,None]+G[None,None,:]+Y+Z+W
        pen=np.maximum(0.0,1.0+np.maximum(np.maximum(Y,Z),W)-Y-Z-W)
        root=float(np.min(child+pen))-1.0
    else:
        # Four children on a coarser exact grid; use the same N for d=4 root.
        A=grid[:,None,None,None]; B=grid[None,:,None,None]; C=grid[None,None,:,None]; D=grid[None,None,None,:]
        child=G[:,None,None,None]+G[None,:,None,None]+G[None,None,:,None]+G[None,None,None,:]+A+B+C+D
        pen=np.maximum(0.0,1.0+np.maximum(np.maximum(A,B),np.maximum(C,D))-A-B-C-D)
        root=float(np.min(child+pen))-1.0
    return {"d":d,"N":N,"iters":it+1,"diff":diff,"root_cost":root,
            "regular_LP":d/(2*(d-1)),"cost_density":1.0+root,"benefit":-root,"sec":time.time()-t0,
            "G_min":float(G.min()),"G_max":float(G.max())}


def main():
    ds=[int(x) for x in sys.argv[1:]] or [3,4]
    out=[regular_tree(d,120 if d==3 else 70,200,init=init) for d in ds for init in (1.0,2.0,10.0)]
    p=ROOT/"decycling_results/finiten/r2495_tree_message_probe.json"
    p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)

if __name__=="__main__": main()

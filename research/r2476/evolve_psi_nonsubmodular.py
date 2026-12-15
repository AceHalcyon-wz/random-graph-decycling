# -*- coding: utf-8 -*-
"""Evolutionary search for excess-cycle non-submodularity."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2476.check_psi_submodularity import psi


def max_violation(n,edges):
    vals=np.array([psi(n,edges,m) for m in range(1<<n)],dtype=np.int16)
    masks=np.arange(1<<n,dtype=np.int32)
    best=0; pair=None
    for a in range(1<<n):
        d=vals[a]+vals-vals[a|masks]-vals[a&masks]
        j=int(d.argmax())
        if d[j]>best: best=int(d[j]); pair=(a,j)
    return best,pair,vals


def main():
    rng=np.random.default_rng(24769)
    out=[]
    for n in (8,9,10):
        pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
        best_all=0; best_data=None; t0=time.time()
        for restart in range(20):
            em=int(rng.integers(1<<len(pairs)))
            edges=[pairs[i] for i in range(len(pairs)) if em>>i&1]
            cur,_,_=max_violation(n,edges)
            for it in range(300):
                em2=em^(1<<int(rng.integers(len(pairs))))
                edges2=[pairs[i] for i in range(len(pairs)) if em2>>i&1]
                val,pair,vals=max_violation(n,edges2)
                temp=max(0.05,1.0*(1-it/300))
                if val>=cur or rng.random()<np.exp((val-cur)/temp):
                    em,edges,cur=em2,edges2,val
                if cur>best_all:
                    best_all=cur; best_data={"n":n,"edges":edges,"violation":cur,"pair":pair,
                                             "values":[int(vals[pair[0]]),int(vals[pair[1]]),int(vals[pair[0]|pair[1]]),int(vals[pair[0]&pair[1]])]}
                if best_all>0: break
            if best_all>0: break
        out.append({"n":n,"best":best_all,"data":best_data,"sec":time.time()-t0})
        print(json.dumps(out[-1]),flush=True)
        if best_all>0: break
    p=ROOT/"decycling_results/finiten/r2476_psi_nonsubmodular_evolve.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__": main()

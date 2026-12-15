# -*- coding: utf-8 -*-
"""Degree-dependent retention optimized by the cycle-rank half bound."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import poisson

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))


def core_stats(c,q,K=100):
    p=pois=poisson.pmf(np.arange(K+1),c)
    kap=float(p@q)
    def f(r):
        d=np.arange(K+1)
        s=1-r
        surv=1-s**np.maximum(d-1,0)
        size_bias=d*p/c
        return float(size_bias@(q*surv))
    r=1.0
    for _ in range(10000):
        nr=f(r)
        if abs(nr-r)<1e-14: break
        r=nr
    d=np.arange(K+1); s=1-r
    u=1-s**d-d*r*s**np.maximum(d-1,0)
    core=float(p@(q*u))
    v=1-s**np.maximum(d-1,0)
    edges=float(p@(q*d*r*v))/2
    rank=max(0.0,edges-core)
    bound=1-kap+rank/2
    return {"kap":kap,"rho":r,"core":core,"edges":edges,"rank":rank,"bound":bound}


def main():
    out=[]
    for c in (1.5,2.0,3.0,4.0,6.0):
        K=100; p=poisson.pmf(np.arange(K+1),c); best=None
        for L in range(2,20):
            base=np.zeros(K+1); base[:L]=1
            for t in np.linspace(0,1,101):
                q=base.copy(); q[L]=t
                st=core_stats(c,q,K)
                if best is None or st["bound"]<best["bound"]:
                    best={"L":L,"t":float(t),**st}
        out.append({"c":c,"best":best}); print(json.dumps(out[-1]),flush=True)
    p=ROOT/"decycling_results/finiten/r2474_retention_rank_bound.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()

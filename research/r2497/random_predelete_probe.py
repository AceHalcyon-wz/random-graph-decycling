# -*- coding: utf-8 -*-
"""One R2497 probe: independent random pre-deletion before the core fluid."""
import json, sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from decycling import mathcore as mc
K=mc.KMAX; IDX=np.arange(K+1,dtype=float)


def thin_core(mu,p):
    keep=1.0-p
    raw=np.zeros(K+1)
    for j in range(2,K+1):
        if mu[j]==0: continue
        k=np.arange(j+1)
        probs=mc.binom_rows(j,keep)[j,:j+1] if hasattr(mc,"binom_rows") else np.array([math_comb(j,int(x))*keep**x*p**(j-x) for x in k])
        raw[:j+1]+=mu[j]*probs
    core,mass,_=mc.peel(raw,K)
    core[0]=core[1]=0.0
    return core,mass


def math_comb(n,k):
    import math
    return math.comb(n,k)


def fluid_cost(mu,dt=1e-4,floor=1e-10,max_steps=2000000):
    mu=mu.copy(); cost=0.0
    for _ in range(max_steps):
        M=float(mu.sum())
        if M<floor: break
        J=int(np.max(np.nonzero(mu>floor)[0]))
        S=float(np.dot(IDX,mu)); beta=2*mu[2]/S
        a=J/(S*(1-beta))
        G=IDX*mu; G[:-1]-=IDX[1:]*mu[1:]
        dmu=-a*G; dmu[J]-=1.0
        # Keep the step small enough not to make any mass negative.
        neg=dmu<0
        step=dt
        if np.any(neg):
            step=min(step,float(np.min(-mu[neg]/dmu[neg]))*0.9)
        if step<1e-12: break
        mu=mu+step*dmu
        mu[np.abs(mu)<floor]=0.0
        mu[0]=mu[1]=0.0
        cost+=step
    return cost,float(mu.sum())


def main():
    mu0,M0=mc.start_mu(3.0) if hasattr(mc,"start_mu") else (None,None)
    if mu0 is None:
        from research.bounds.upper_fluid_ode import start_mu
        mu0,M0=start_mu(3.0)
    rows=[]
    for p in np.linspace(0.0,0.30,31):
        mu,M=thin_core(mu0,float(p))
        fc,rem=fluid_cost(mu)
        rows.append({"p":float(p),"initial":float(p)*M0,"remaining_mass":M,"fluid":fc,"total":float(p)*M0+fc,"rem":rem})
    best=min(rows,key=lambda r:r["total"])
    out={"M0":M0,"baseline":rows[0],"best":best,"rows":rows}
    p=ROOT/"decycling_results/finiten/r2497_random_predelete_probe.json"
    p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)

if __name__=="__main__": main()

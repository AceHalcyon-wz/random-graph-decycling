# -*- coding: utf-8 -*-
"""One R2500 probe: initial non-max-degree control for fluid deletion."""
import json, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2499.fluid_optimality_probe import integrate, K, IDX
from research.bounds.upper_fluid_ode import start_mu

def step_control(mu,j,h,dt=1e-5):
    mu=mu.copy(); t=0.0
    while t<h-1e-15:
        S=float(IDX@mu); D=S-2*mu[2]
        if D<=0: break
        a=j/D; G=IDX*mu; G[:-1]-=IDX[1:]*mu[1:]
        dmu=-a*G; dmu[j]-=1.0
        step=min(dt,h-t)
        neg=dmu<0
        if np.any(neg): step=min(step,float(np.min(-mu[neg]/dmu[neg]))*0.9)
        if step<1e-12: break
        mu=mu+step*dmu; mu[np.abs(mu)<1e-14]=0.0; mu[0]=mu[1]=0.0; t+=step
    return mu,t

def trial(mu,j,h):
    m,t=step_control(mu,j,h)
    return t+integrate(m)

def main():
    specs=[]
    for d in (4,5,6):
        mu=np.zeros(K+1); mu[d]=1.0; specs.append((f"regular{d}",mu))
    mu0,M0=start_mu(3.0); specs.append(("ER3",mu0[:K+1].copy()))
    rows=[]
    for name,mu in specs:
        base=integrate(mu); J=int(np.flatnonzero(mu>1e-12)[-1])
        for j in range(2,J):
            vals=[]
            for h in (0.0,1e-4,5e-4,1e-3,5e-3):
                vals.append(trial(mu,j,h))
            rows.append({"name":name,"J":J,"control_degree":j,"base":base,"costs":vals,"best_delta":min(vals)-base})
    p=ROOT/"decycling_results/finiten/r2500_initial_control_probe.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()

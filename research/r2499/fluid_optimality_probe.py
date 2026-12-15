# -*- coding: utf-8 -*-
"""One R2499 probe: value-gradient certificate for max-degree fluid optimality."""
import json, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.bounds.upper_fluid_ode import start_mu
K=30; IDX=np.arange(K+1,dtype=float)

def integrate(mu0,dt=1e-4,floor=1e-12,store=False):
    mu=mu0[:K+1].copy(); traj=[]; t=0.0
    for _ in range(3000000):
        if mu.sum()<floor: break
        J=int(np.flatnonzero(mu>floor)[-1])
        S=float(IDX@mu); D=S-2*mu[2]; a=J/D
        G=IDX*mu; G[:-1]-=IDX[1:]*mu[1:]
        if store: traj.append((t,mu.copy(),J,a,D,G.copy()))
        dmu=-a*G; dmu[J]-=1.0
        neg=dmu<0; step=dt
        if np.any(neg): step=min(step,float(np.min(-mu[neg]/dmu[neg]))*0.9)
        if step<1e-12: break
        mu=mu+step*dmu; mu[np.abs(mu)<floor]=0.0; mu[0]=mu[1]=0.0; t+=step
    return (t,traj) if store else t

def gradient(mu,eps=1e-6):
    g=np.zeros(K+1); base=integrate(mu)
    for k in range(2,K+1):
        if mu[k]<1e-9: continue
        h=eps*max(1.0,abs(mu[k])); mp=mu.copy(); mm=mu.copy(); mp[k]+=h; mm[k]-=h
        if mm[k]<0: mm[k]=0.0
        g[k]=(integrate(mp)-integrate(mm))/(mp[k]-mm[k])
    return g,base

def main():
    mu0,M0=start_mu(3.0); T,traj=integrate(mu0,store=True)
    picks=sorted(set([0,len(traj)//8,len(traj)//4,len(traj)//2,3*len(traj)//4,7*len(traj)//8,len(traj)-2]))
    rows=[]; global_max=-1e9; worst=None
    for i in picks:
        t,mu,J,a,D,G=traj[i]; lam,base=gradient(mu)
        L=float(lam@G); C=L/D; vals=lam+IDX*C
        mx=float(vals[2:J+1].max()); arg=int(2+np.argmax(vals[2:J+1]))
        if mx>global_max: global_max=mx; worst={"t":t,"J":J,"arg":arg,"max":mx,"hjb":float(vals[J]),"base":base}
        rows.append({"t":t,"J":J,"max_coefficient":mx,"argmax_degree":arg,"hjb_at_J":float(vals[J]),
                     "coefficients":[float(vals[k]) for k in range(2,J+1)]})
    out={"baseline_cost":T,"steps":len(traj),"global_max_coefficient":global_max,"worst":worst,"rows":rows,
         "criterion":"max-degree optimal if lambda_k+kC <= 1 with equality at k=J"}
    p=ROOT/"decycling_results/finiten/r2499_fluid_optimality_probe.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

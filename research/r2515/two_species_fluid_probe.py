# -*- coding: utf-8 -*-
"""One R2515 probe: two-species witness/non-witness fluid."""
import json, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.bounds.upper_fluid_ode import start_mu
K=60; IDX=np.arange(K+1,dtype=float)

def run(mu0,dt=1e-4,floor=1e-12):
    mu=mu0[:K+1].copy(); S1=float(IDX@mu); p2=2*mu[2]/S1
    W=np.zeros(K+1)
    for k in range(2,K+1): W[k]=mu[k]*p2**k
    t=0.0; witness_deletions=0.0; nonwitness_deletions=0.0
    for _ in range(3000000):
        if mu.sum()<floor: break
        S=float(IDX@mu); m1=float((IDX*IDX)@mu)/S
        scores=[]
        for k in range(2,K+1):
            if mu[k]>floor: scores.append((k-2 if W[k]>floor else k-m1,k))
        score,J=max(scores)
        witness=W[J]>floor
        dmu=np.zeros(K+1); dW=np.zeros(K+1)
        if witness:
            dmu[J]-=1.0; dmu[2]-=J; dW[J]-=1.0
        else:
            D=S-2*mu[2]; a=J/D
            G=IDX*mu; G[:-1]-=IDX[1:]*mu[1:]
            dmu=-a*G; dmu[J]-=1.0
            GW=IDX*W; GW[:-1]-=IDX[1:]*W[1:]
            dW=-a*GW
        step=dt; neg=(dmu<0)|(dW<0)
        if np.any(neg):
            ratios=[]
            if np.any(dmu<0): ratios.extend((-mu[dmu<0]/dmu[dmu<0]).tolist())
            if np.any(dW<0): ratios.extend((-W[dW<0]/dW[dW<0]).tolist())
            step=min(step,float(min(ratios))*0.9)
        if step<1e-12: break
        mu+=step*dmu; W+=step*dW
        mu[np.abs(mu)<floor]=0.0; W[np.abs(W)<floor]=0.0; mu[0]=mu[1]=0.0; W[0]=W[1]=0.0
        t+=step
        if witness: witness_deletions+=step
        else: nonwitness_deletions+=step
    return {"cost":t,"witness_deletions":witness_deletions,"nonwitness_deletions":nonwitness_deletions,"remaining":float(mu.sum())}

def main():
    mu0,M0=start_mu(3.0); out=run(mu0); out["baseline"]=0.14072; out["theta_rs"]=0.13480
    p=ROOT/"decycling_results/finiten/r2515_two_species_fluid_probe.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

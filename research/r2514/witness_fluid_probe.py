# -*- coding: utf-8 -*-
"""One R2514 probe: witness-deletion fluid ODE."""
import json, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.bounds.upper_fluid_ode import start_mu
K=60; IDX=np.arange(K+1,dtype=float)

def run(mu0,dt=1e-5,floor=1e-12):
    mu=mu0[:K+1].copy(); t=0.0; steps=0
    while mu.sum()>floor and steps<10000000:
        nz=np.flatnonzero(mu>floor); J=int(nz[-1]); d=np.zeros(K+1); d[J]-=1.0; d[2]-=J
        step=dt; neg=d<0
        if np.any(neg): step=min(step,float(np.min(-mu[neg]/d[neg]))*0.9)
        if step<1e-12: break
        mu+=step*d; mu[np.abs(mu)<floor]=0.0; mu[0]=mu[1]=0.0; t+=step; steps+=1
    return t,float(mu.sum()),steps

def main():
    mu0,M0=start_mu(3.0); cost,rem,steps=run(mu0)
    out={"cost":cost,"remaining":rem,"steps":steps,"baseline_u_inf":0.14072,"theta_rs":0.13480}
    p=ROOT/"decycling_results/finiten/r2514_witness_fluid_probe.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

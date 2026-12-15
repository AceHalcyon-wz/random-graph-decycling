# -*- coding: utf-8 -*-
"""One R2515 probe: initial witness reservoir versus CoreHD deletion mass."""
import json, math, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.bounds.upper_fluid_ode import start_mu
K=60; IDX=np.arange(K+1,dtype=float); LAM=2.8214393721220787; NU2=0.7725471287721577

def corehd_masses(mu0,dt=1e-4,floor=1e-12):
    mu=mu0[:K+1].copy(); mass=np.zeros(K+1)
    for _ in range(3000000):
        if mu.sum()<floor: break
        J=int(np.flatnonzero(mu>floor)[-1]); S=float(IDX@mu); D=S-2*mu[2]; a=J/D
        G=IDX*mu; G[:-1]-=IDX[1:]*mu[1:]; dmu=-a*G; dmu[J]-=1.0
        step=dt; neg=dmu<0
        if np.any(neg): step=min(step,float(np.min(-mu[neg]/dmu[neg]))*0.9)
        if step<1e-12: break
        mu+=step*dmu; mu[np.abs(mu)<floor]=0.0; mu[0]=mu[1]=0.0; mass[J]+=step
    return mass

def main():
    mu0,M0=start_mu(3.0); mu0=mu0[:K+1]; mass=corehd_masses(mu0); S1=float(IDX@mu0); p2=2*mu0[2]/S1
    rows=[]
    for k in range(2,21):
        reservoir=mu0[k]*p2**k
        rows.append({"k":k,"reservoir":reservoir,"corehd_deletions":mass[k],"ratio":reservoir/mass[k] if mass[k]>0 else None})
    out={"rows":rows,"total_corehd":float(mass.sum()),"min_ratio":min(r["ratio"] for r in rows if r["ratio"] is not None)}
    p=ROOT/"decycling_results/finiten/r2515_reservoir_compare_probe.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

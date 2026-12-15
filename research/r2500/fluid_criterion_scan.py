# -*- coding: utf-8 -*-
"""One R2500 probe: test the fluid HJB criterion on other degree laws."""
import json, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2499.fluid_optimality_probe import integrate, gradient, K, IDX

def probe(name,mu):
    T,traj=integrate(mu,store=True); rows=[]
    for i in sorted(set([0,len(traj)//4,len(traj)//2,3*len(traj)//4])):
        if i>=len(traj): continue
        t,m,J,a,D,G=traj[i]; lam,base=gradient(m)
        C=float(lam@G)/D; vals=lam+IDX*C
        mx=float(vals[2:J+1].max()); arg=int(2+np.argmax(vals[2:J+1]))
        rows.append({"t":t,"J":J,"max":mx,"arg":arg,"hjb":float(vals[J]),"coeff":[float(vals[k]) for k in range(2,J+1)]})
    return {"name":name,"cost":T,"rows":rows}

def main():
    specs=[]
    for d in (3,4,5,6):
        mu=np.zeros(K+1); mu[d]=1.0; specs.append((f"regular{d}",mu))
    for name,pairs in [("mix2_4",[(2,.5),(4,.5)]),("mix2_10",[(2,.8),(10,.2)]),("mix3_10",[(3,.5),(10,.5)]),("mix2_3",[(2,.5),(3,.5)]),("mix2_6",[(2,.7),(6,.3)])]:
        mu=np.zeros(K+1)
        for d,p in pairs: mu[d]=p
        specs.append((name,mu))
    out=[probe(name,mu) for name,mu in specs]
    p=ROOT/"decycling_results/finiten/r2500_fluid_criterion_scan.json"; p.write_text(json.dumps(out,indent=1),encoding="utf-8")
    print(json.dumps(out),flush=True)
if __name__=="__main__": main()

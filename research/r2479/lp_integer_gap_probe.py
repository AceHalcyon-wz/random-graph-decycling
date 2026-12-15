# -*- coding: utf-8 -*-
"""Compare strengthened LP and integer PFDS optima on ER samples."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2479.twopt_cuts_probe import generate_cuts,solve


def matrices(n,edges,cuts):
    m=len(edges);nv=n+2*m;rows=[];cols=[];data=[];rhs=[]
    def add(ent,b):
        r=len(rhs)
        for c,v in ent:rows.append(r);cols.append(c);data.append(float(v))
        rhs.append(float(b))
    for k,(a,b) in enumerate(edges):
        a=int(a);b=int(b);w0=n+2*k;w1=w0+1
        add([(a,1),(b,1),(w0,-1),(w1,-1)],1);add([(w0,1),(a,-1)],0);add([(w1,1),(b,-1)],0)
    for v in range(n):
        ent=[(v,-1)]
        for k,(a,b) in enumerate(edges):
            if int(a)==v:ent.append((n+2*k,1))
            elif int(b)==v:ent.append((n+2*k+1,1))
        add(ent,0)
    for sub in cuts:add([(v,1) for v in sub],len(sub)-1)
    return coo_matrix((data,(rows,cols)),shape=(len(rhs),nv)).tocsr(),np.array(rhs),nv


def main():
    rng=np.random.default_rng(24798);out=[]
    for n in (100,200,500):
        edges=sample_er(n,3.0,rng);res=solve(n,edges,[]);cuts=generate_cuts(n,edges,res.x[:n],247980,3000);res=solve(n,edges,cuts)
        A,b,nv=matrices(n,edges,cuts);c=np.zeros(nv);c[:n]=-1
        integrality=np.zeros(nv);integrality[:n]=1
        bounds=Bounds(np.zeros(nv), np.r_[np.ones(n), np.full(2*len(edges), np.inf)])
        t0=time.time();ip=milp(c,integrality=integrality,bounds=bounds,constraints=LinearConstraint(A,-np.inf,b),options={'time_limit':120})
        row={"n":n,"cuts":len(cuts),"lp":float(-res.fun),"ip_success":bool(ip.success),"ip_K":float(-ip.fun) if ip.fun is not None else None,
             "gap":float(-res.fun+ip.fun) if ip.fun is not None else None,"sec":time.time()-t0,"message":ip.message}
        out.append(row);print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2479_lp_integer_gap_probe.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":main()

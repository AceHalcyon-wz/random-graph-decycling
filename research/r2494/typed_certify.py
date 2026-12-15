# -*- coding: utf-8 -*-
"""Seeded cap-aware cutting planes for the R2494 typed coordinate."""
import json, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2494.typed_meanfield import distributions, typed_beta_and_cut
from research.r2494.typed_optimize import optimize


def certify(K=4,max_iter=60):
    opt=optimize(K,maxiter=400)
    D=opt["D"]; types,pv,pe=opt["types"],opt["pv"],opt["pe"]
    pairs=opt["pairs"]; xstar=opt["x"]; T=len(types); nx=len(pairs); nv=nx+T
    pid={p:i for i,p in enumerate(pairs)}
    def xid(i,j): return pid[(min(i,j),max(i,j))]
    edge=np.zeros(nx)
    for i,(d,m) in enumerate(types):
        for j in range(T): edge[xid(i,j)] += 0.5*pv[i]*d*pe[j]
    c=np.zeros(nv); c[:nx]=edge; c[nx:]=-pv
    rows=[]; cols=[]; vals=[]; rhs=[]; rr=0
    for j in range(nv):
        rows.append(rr); cols.append(j); vals.append(1.0); rhs.append(1.0); rr+=1
    def add_cut(i,d,a):
        nonlocal rr
        be,const,coef=typed_beta_and_cut(i,d,a,pe,True)
        row=np.zeros(nv); row[nx+i]=1.0
        for j in range(T): row[xid(i,j)] -= coef[j]
        nz=np.flatnonzero(np.abs(row)>1e-14)
        for j in nz:
            rows.append(rr); cols.append(int(j)); vals.append(float(row[j]))
        rhs.append(float(const)); rr+=1
        return be
    # Seed at the concave optimizer point.
    for i,(d,m) in enumerate(types):
        a=np.array([xstar[xid(i,j)] for j in range(T)])
        add_cut(i,d,a)
    hist=[]; t0=time.time()
    for it in range(max_iter):
        A=coo_matrix((vals,(rows,cols)),shape=(rr,nv)).tocsr()
        res=linprog(c,A_ub=A,b_ub=np.array(rhs),bounds=[(0.0,None)]*nv,method="highs")
        if not res.success: raise RuntimeError(res.message)
        x=res.x[:nx]; B=-float(res.fun)
        hist.append({"iter":it,"B_upper":B,"decycling_upper":D["nu_b"]*B,"constraints":rr,"sec":time.time()-t0})
        for i,(d,m) in enumerate(types):
            a=np.array([x[xid(i,j)] for j in range(T)])
            add_cut(i,d,a)
        if it>0 and abs(hist[-1]["B_upper"]-hist[-2]["B_upper"])<1e-10: break
    return {"K":K,"types":T,"variables":nv,"constraints":rr,"history":hist,
            "optimizer_benefit":opt["benefit"],"optimizer_decycling":opt["decycling"],
            "last_decycling_upper":hist[-1]["decycling_upper"],"sec":time.time()-t0}


def main():
    K=int(sys.argv[1]) if len(sys.argv)>1 else 4
    out=certify(K)
    p=ROOT/f"decycling_results/finiten/r2494_typed_certify_k{K}.json"
    p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)

if __name__=="__main__": main()

# -*- coding: utf-8 -*-
"""Typed local mean-field primal ownership LP for R2494."""
import json, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2494.typed_meanfield import distributions


def solve_primal(K=6, margin=0.0):
    D=distributions(3.0,K)
    types,pv,pe=D["types"],D["pv"],D["pe"]
    T=len(types); ny=T*T; nv=T+ny
    def yi(i,j): return T+i*T+j
    c=np.zeros(nv); c[:T]=-pv
    rows=[]; cols=[]; vals=[]; rhs=[]; rr=0
    # y_{i,j} <= x_i
    for i in range(T):
        for j in range(T):
            rows += [rr,rr]; cols += [yi(i,j),i]; vals += [1.0,-1.0]; rhs.append(0.0); rr+=1
    # capacity sum_j pe_j y_{i,j} <= x_i
    for i in range(T):
        rows.append(rr); cols.append(i); vals.append(-1.0)
        for j in range(T):
            rows.append(rr); cols.append(yi(i,j)); vals.append(float(types[i][0]*pe[j]))
        rhs.append(-margin); rr+=1
    # edge constraint x_i+x_j-y_{i,j}-y_{j,i} <= 1
    for i in range(T):
        for j in range(i,T):
            rows += [rr,rr]; cols += [i,j]; vals += [1.0,1.0]
            if i==j:
                rows.append(rr); cols.append(yi(i,j)); vals.append(-2.0)
            else:
                rows += [rr,rr]; cols += [yi(i,j),yi(j,i)]; vals += [-1.0,-1.0]
            rhs.append(1.0); rr+=1
    A=coo_matrix((vals,(rows,cols)),shape=(rr,nv)).tocsr()
    t0=time.time()
    res=linprog(c,A_ub=A,b_ub=np.array(rhs),bounds=[(0.0,1.0)]*T+[(0.0,None)]*ny,method="highs")
    if not res.success: raise RuntimeError(res.message)
    x=res.x[:T]; y=res.x[T:].reshape(T,T)
    kept=float(np.dot(pv,x)); benefit=1.0-kept
    # Minimum slack among nondegenerate mean-field constraints.
    cap_slack=x-np.sum(y*pe[None,:],axis=1)
    own_slack=x[:,None]-y
    edge_slack=np.ones((T,T))
    for i in range(T):
        for j in range(T): edge_slack[i,j]=1.0-x[i]-x[j]+y[i,j]+y[j,i]
    return {"D":D,"x":x,"y":y,"kept_per_branch":kept,"benefit_per_branch":benefit,
            "decycling":D["nu_b"]*benefit,"min_cap_slack":float(cap_slack.min()),
            "min_own_slack":float(own_slack.min()),"min_edge_slack":float(edge_slack.min()),
            "variables":nv,"constraints":rr,"sec":time.time()-t0,"res":res}


def main():
    K=int(sys.argv[1]) if len(sys.argv)>1 else 6
    margin=float(sys.argv[2]) if len(sys.argv)>2 else 0.0
    out=solve_primal(K,margin)
    slim={k:v for k,v in out.items() if k not in ("D","x","y","res")}
    slim["D"]={k:out["D"][k] for k in ("rho","lambda","nu2","nu_b","r3","K","c")}
    slim["x_min"]=float(out["x"].min()); slim["x_max"]=float(out["x"].max())
    p=ROOT/f"decycling_results/finiten/r2494_typed_primal_k{K}.json"
    p.write_text(json.dumps(slim,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(slim,ensure_ascii=False),flush=True)

if __name__=="__main__": main()

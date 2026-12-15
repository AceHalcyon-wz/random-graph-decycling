# -*- coding: utf-8 -*-
"""Direct concave optimization for the R2494 typed local mean-field probe."""
import json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2494.typed_meanfield import distributions, count_vectors


def build(K):
    D=distributions(3.0,K)
    types,pv,pe=D["types"],D["pv"],D["pe"]
    T=len(types); pairs=[(i,j) for i in range(T) for j in range(i,T)]
    pid={p:k for k,p in enumerate(pairs)}; nx=len(pairs)
    def xid(i,j): return pid[(min(i,j),max(i,j))]
    edge=np.zeros(nx)
    for i,(d,m) in enumerate(types):
        for j in range(T): edge[xid(i,j)] += 0.5*pv[i]*d*pe[j]
    return D,types,pv,pe,pairs,pid,xid,edge


def beta_grad(d,a,pe):
    vals=[]; probs=[]; members=[]
    for j,v in enumerate(a):
        v=float(v); found=None
        for g,v0 in enumerate(vals):
            if abs(v-v0)<=1e-11: found=g; break
        if found is None:
            vals.append(v); probs.append(float(pe[j])); members.append([j])
        else:
            probs[found]+=float(pe[j]); members[found].append(j)
    G=len(vals); beta=0.0; grad=np.zeros(len(a))
    for cnt in count_vectors(vals,d):
        prob=math.factorial(d)
        for g,c in enumerate(cnt): prob *= probs[g]**c/math.factorial(c)
        if prob==0.0: continue
        s=sum(cnt[g]*vals[g] for g in range(G))
        mx=max((vals[g] for g in range(G) if cnt[g]>0),default=0.0)
        y=s-mx
        beta += prob*min(1.0,max(0.0,y))
        if y <= 1.0+1e-12:
            tied=[g for g in range(G) if cnt[g]>0 and abs(vals[g]-mx)<=1e-11]
            capweight=0.5 if abs(y-1.0)<=1e-12 else 1.0
            for g in range(G):
                if cnt[g]==0: continue
                w=prob*capweight*(cnt[g]-(1.0/len(tied) if g in tied else 0.0))
                for j in members[g]: grad[j]+=w
    return beta,grad


def optimize(K=5,maxiter=300):
    D,types,pv,pe,pairs,pid,xid,edge=build(K)
    T=len(types); nx=len(pairs)
    cache={}
    def fg(x):
        key=x.tobytes()
        if key in cache: return cache[key]
        B=-float(np.dot(edge,x)); g=-edge.copy()
        for i,(d,m) in enumerate(types):
            a=np.array([x[xid(i,j)] for j in range(T)])
            be,gb=beta_grad(d,a,pe)
            B += pv[i]*be
            for j in range(T): g[xid(i,j)] += pv[i]*gb[j]
        cache[key]=(-B,-g)
        return cache[key]
    x0=np.zeros(nx)
    # Seed with the deterministic degree-pair load 1/max(d_i,d_j)-1.
    for p,(i,j) in enumerate(pairs):
        di=types[i][0]; dj=types[j][0]
        x0[p]=1.0/max(di,dj)-1 if False else 1.0/(max(di,dj)-1)
    t0=time.time()
    res=minimize(fg,x0,jac=True,method="SLSQP",bounds=[(0.0,1.0)]*nx,
                 options={"ftol":1e-12,"maxiter":maxiter,"disp":False})
    val,grad=fg(res.x)
    gB=-grad
    box_extra=float(np.sum(np.maximum(gB,0.0)*(1.0-res.x))+np.sum(np.minimum(gB,0.0)*(-res.x)))
    return {"D":D,"types":types,"pv":pv,"pe":pe,"pairs":pairs,"x":res.x,
            "benefit":-val,"box_upper":-val+box_extra,"box_extra":box_extra,
            "decycling":D["nu_b"]*(-val),"decycling_box_upper":D["nu_b"]*(-val+box_extra),"success":bool(res.success),
            "message":str(res.message),"nit":int(res.nit),"sec":time.time()-t0,
            "grad_max":float(np.max(np.abs(grad)))}


def main():
    K=int(sys.argv[1]) if len(sys.argv)>1 else 5
    out=optimize(K)
    slim={k:v for k,v in out.items() if k not in ("D","types","pv","pe","pairs","x")}
    slim["D"]={k:out["D"][k] for k in ("rho","lambda","nu2","nu_b","r3","K","c")}
    slim["x_nonzero"]=int(np.sum(out["x"]>1e-9)); slim["x_max"]=float(out["x"].max())
    p=ROOT/f"decycling_results/finiten/r2494_typed_optimize_k{K}.json"
    p.write_text(json.dumps(slim,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(slim,ensure_ascii=False),flush=True)

if __name__=="__main__": main()

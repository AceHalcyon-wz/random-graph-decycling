# -*- coding: utf-8 -*-
"""Sampled valid cuts for a rigorous upper bound on the R2494 typed coordinate."""
import json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2494.typed_meanfield import distributions
from research.r2494.typed_optimize import optimize as optimize4


def extend_candidate(K):
    opt=optimize4(4,maxiter=400)
    t4=opt["types"]; p4=opt["pairs"]; x4=opt["x"]
    id4={p:i for i,p in enumerate(p4)}
    D=distributions(3.0,K); types=D["types"]
    pairs=[(i,j) for i in range(len(types)) for j in range(i,len(types))]
    x=np.zeros(len(pairs))
    for k,(i,j) in enumerate(pairs):
        di,mi=types[i]; dj,mj=types[j]
        if di<=4 and dj<=4:
            a=t4.index((di,mi)); b=t4.index((dj,mj))
            x[k]=x4[id4[(min(a,b),max(a,b))]]
        else:
            x[k]=1.0/(max(di,dj)-1)
    return D,types,pairs,x


def sampled_cut(d,a,pe,rng,S=20000):
    seq=rng.choice(len(a),size=(S,d),p=pe)
    loads=a[seq]
    y=loads.sum(axis=1)-loads.max(axis=1)
    theta=(y>=1.0-1e-12).astype(float)
    argmax=seq[np.arange(S),np.argmax(loads,axis=1)]
    const=float(theta.mean())
    coef=np.zeros(len(a))
    active=(theta<0.5)
    if active.sum()>0:
        counts=np.bincount(seq[active].ravel(),minlength=len(a))
        amax=np.bincount(argmax[active],minlength=len(a))
        coef=(counts-amax)/S
    return const,coef


def solve(K=6,S=20000,max_iter=80):
    D,types,pairs,x=extend_candidate(K)
    pv,pe=D["pv"],D["pe"]; T=len(types); nx=len(pairs); nv=nx+T
    pid={p:i for i,p in enumerate(pairs)}
    def xid(i,j): return pid[(min(i,j),max(i,j))]
    edge=np.zeros(nx)
    for i,(d,m) in enumerate(types):
        for j in range(T): edge[xid(i,j)] += 0.5*pv[i]*d*pe[j]
    c=np.zeros(nv); c[:nx]=edge; c[nx:]=-pv
    rows=[]; cols=[]; vals=[]; rhs=[]; rr=0
    for j in range(nv):
        rows.append(rr); cols.append(j); vals.append(1.0); rhs.append(1.0); rr+=1
    def add_cut(i,d,a,it):
        nonlocal rr
        rng=np.random.default_rng(2494000+1000*it+i)
        const,coef=sampled_cut(d,a,pe,rng,S)
        row=np.zeros(nv); row[nx+i]=1.0
        for j in range(T): row[xid(i,j)] -= coef[j]
        nz=np.flatnonzero(np.abs(row)>1e-14)
        for j in nz:
            rows.append(rr); cols.append(int(j)); vals.append(float(row[j]))
        rhs.append(float(const)); rr+=1
    # Seed at extended K=4 optimum.
    for i,(d,m) in enumerate(types):
        a=np.array([x[xid(i,j)] for j in range(T)])
        add_cut(i,d,a,-1)
    hist=[]; t0=time.time(); last=None
    for it in range(max_iter):
        A=coo_matrix((vals,(rows,cols)),shape=(rr,nv)).tocsr()
        res=linprog(c,A_ub=A,b_ub=np.array(rhs),bounds=[(0.0,None)]*nv,method="highs")
        if not res.success: raise RuntimeError(res.message)
        x=res.x[:nx]; B=-float(res.fun)
        hist.append({"iter":it,"B_upper":B,"decycling_upper":D["nu_b"]*B,"constraints":rr,"sec":time.time()-t0})
        for i,(d,m) in enumerate(types):
            a=np.array([x[xid(i,j)] for j in range(T)])
            add_cut(i,d,a,it)
        if last is not None and abs(B-last)<1e-9: break
        last=B
    return {"K":K,"S":S,"types":T,"variables":nv,"constraints":rr,"history":hist,
            "last_decycling_upper":hist[-1]["decycling_upper"],"sec":time.time()-t0,
            "A":A,"b":np.array(rhs),"c":c,"res":res,"D":D,"types_list":types,"pairs":pairs}


def main():
    K=int(sys.argv[1]) if len(sys.argv)>1 else 6
    S=int(sys.argv[2]) if len(sys.argv)>2 else 20000
    out=solve(K,S)
    slim={k:v for k,v in out.items() if k not in ("A","b","c","res","D","types_list","pairs")}
    slim["D"]={k:out["D"][k] for k in ("rho","lambda","nu2","nu_b","r3","K","c")}
    p=ROOT/f"decycling_results/finiten/r2494_typed_sampled_k{K}.json"
    p.write_text(json.dumps(slim,ensure_ascii=False,indent=1),encoding="utf-8")
    from scipy.sparse import save_npz
    save_npz(ROOT/f"decycling_results/finiten/r2494_typed_A_k{K}.npz",out["A"])
    np.savez_compressed(ROOT/f"decycling_results/finiten/r2494_typed_data_k{K}.npz",b=out["b"],c=out["c"],x=out["res"].x,dual=out["res"].ineqlin.marginals)
    print(json.dumps(slim,ensure_ascii=False),flush=True)

if __name__=="__main__": main()

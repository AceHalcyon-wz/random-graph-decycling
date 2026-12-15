# -*- coding: utf-8 -*-
"""One R2495 probe: neighbor-degree histogram types (n3,n4,n5plus)."""
import json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, save_npz

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))


def distributions(c=3.0,K=8):
    from scipy.optimize import brentq
    rho=brentq(lambda x:1.0-math.exp(-c*x)-x,1e-12,1.0)
    lam=c*rho; nu2=1.0-math.exp(-lam)*(1.0+lam); nu_b=1.0-math.exp(-lam)*(1.0+lam+lam*lam/2.0)
    poi=[math.exp(-lam)*lam**k/math.factorial(k) for k in range(K+1)]
    Q=[0.0 if k<3 else poi[k]/nu_b for k in range(K+1)]
    R=[0.0 if k<3 else poi[k-1]/nu2 for k in range(K+1)]
    zq=sum(Q); zr=sum(R); Q=[v/zq for v in Q]; R=[v/zr for v in R]
    p3,p4=R[3],R[4]; p5=1.0-p3-p4
    types=[]
    for d in range(3,K+1):
        for a in range(d+1):
            for b in range(d-a+1): types.append((d,a,b))
    def multi(n,a,b):
        if a+b>n: return 0.0
        return math.factorial(n)/(math.factorial(a)*math.factorial(b)*math.factorial(n-a-b))*p3**a*p4**b*p5**(n-a-b)
    pv=np.array([Q[d]*multi(d,a,b) for d,a,b in types])
    pe=np.array([R[d]*multi(d-1,a,b) for d,a,b in types])
    return {"rho":rho,"lambda":lam,"nu2":nu2,"nu_b":nu_b,"Q":Q,"R":R,
            "p3":p3,"p4":p4,"p5":p5,"types":types,"pv":pv,"pe":pe,"K":K,"c":c}


def old_candidate(D):
    """Extend the R2494 (d,m) LP primal to (d,n3,n4) types."""
    types=D["types"]; K=D["K"]
    old=np.load(ROOT/"decycling_results/finiten/r2494_typed_data_k10.npz")
    xold=old["x"]
    oldtypes=[]
    for d in range(3,11):
        for m in range(d+1): oldtypes.append((d,m))
    oldpairs=[]; pid={}
    for i in range(len(oldtypes)):
        for j in range(i,len(oldtypes)):
            pid[(i,j)]=len(oldpairs); oldpairs.append((i,j))
    idx={t:i for i,t in enumerate(oldtypes)}
    pairs=[(i,j) for i in range(len(types)) for j in range(i,len(types))]
    x=np.zeros(len(pairs))
    for k,(i,j) in enumerate(pairs):
        di,ai,bi=types[i]; dj,aj,bj=types[j]
        oi=idx[(di,ai)]; oj=idx[(dj,aj)]
        x[k]=xold[pid[(min(oi,oj),max(oi,oj))]]
    return pairs,x


def sampled_cut(d,a,pe,rng,S):
    seq=rng.choice(len(a),size=(S,d),p=pe)
    loads=a[seq]; y=loads.sum(axis=1)-loads.max(axis=1)
    theta=(y>=1.0-1e-12).astype(float)
    argmax=seq[np.arange(S),np.argmax(loads,axis=1)]
    const=float(theta.mean()); coef=np.zeros(len(a)); active=theta<0.5
    if active.sum()>0:
        counts=np.bincount(seq[active].ravel(),minlength=len(a))
        amax=np.bincount(argmax[active],minlength=len(a))
        coef=(counts-amax)/S
    return const,coef


def solve(K=6,S=10000,max_iter=60):
    D=distributions(3.0,K); types,pv,pe=D["types"],D["pv"],D["pe"]
    pairs,x=old_candidate(D); T=len(types); nx=len(pairs); nv=nx+T
    pid={p:i for i,p in enumerate(pairs)}
    def xid(i,j): return pid[(min(i,j),max(i,j))]
    c=np.zeros(nv)
    for i,(d,a,b) in enumerate(types):
        for j in range(T): c[xid(i,j)] += 0.5*pv[i]*d*pe[j]
    c[nx:]=-pv
    rows=[]; cols=[]; vals=[]; rhs=[]; rr=0
    for j in range(nv):
        rows.append(rr); cols.append(j); vals.append(1.0); rhs.append(1.0); rr+=1
    def add_cut(i,d,a,it):
        nonlocal rr
        rng=np.random.default_rng(2495000+1000*it+i)
        const,coef=sampled_cut(d,a,pe,rng,S)
        row=np.zeros(nv); row[nx+i]=1.0
        for j in range(T): row[xid(i,j)] -= coef[j]
        nz=np.flatnonzero(np.abs(row)>1e-14)
        for j in nz:
            rows.append(rr); cols.append(int(j)); vals.append(float(row[j]))
        rhs.append(float(const)); rr+=1
    for i,(d,a,b) in enumerate(types): add_cut(i,d,np.array([x[xid(i,j)] for j in range(T)]),-1)
    hist=[]; t0=time.time(); last=None
    for it in range(max_iter):
        A=coo_matrix((vals,(rows,cols)),shape=(rr,nv)).tocsr()
        res=linprog(c,A_ub=A,b_ub=np.array(rhs),bounds=[(0.0,None)]*nv,method="highs")
        if not res.success: raise RuntimeError(res.message)
        x=res.x[:nx]; B=-float(res.fun)
        hist.append({"iter":it,"B_upper":B,"decycling_upper":D["nu_b"]*B,"constraints":rr,"sec":time.time()-t0})
        for i,(d,a,b) in enumerate(types): add_cut(i,d,np.array([x[xid(i,j)] for j in range(T)]),it)
        if last is not None and abs(B-last)<1e-8: break
        last=B
    return {"D":D,"types":types,"pairs":pairs,"A":A,"b":np.array(rhs)[:A.shape[0]],"c":c,"res":res,"history":hist,
            "last_decycling_upper":hist[-1]["decycling_upper"],"sec":time.time()-t0}


def main():
    K=int(sys.argv[1]) if len(sys.argv)>1 else 6
    S=int(sys.argv[2]) if len(sys.argv)>2 else 10000
    out=solve(K,S)
    slim={k:v for k,v in out.items() if k not in ("D","types","pairs","A","b","c","res")}
    slim["D"]={k:out["D"][k] for k in ("rho","lambda","nu2","nu_b","p3","p4","p5","K","c")}
    slim["types"]=len(out["types"]); slim["variables"]=len(out["c"])
    p=ROOT/f"decycling_results/finiten/r2495_histogram_k{K}.json"
    p.write_text(json.dumps(slim,ensure_ascii=False,indent=1),encoding="utf-8")
    save_npz(ROOT/f"decycling_results/finiten/r2495_histogram_A_k{K}.npz",out["A"])
    np.savez_compressed(ROOT/f"decycling_results/finiten/r2495_histogram_data_k{K}.npz",b=out["b"],c=out["c"],x=out["res"].x,dual=out["res"].ineqlin.marginals)
    print(json.dumps(slim,ensure_ascii=False),flush=True)

if __name__=="__main__": main()

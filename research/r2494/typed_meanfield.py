# -*- coding: utf-8 -*-
"""One R2494 probe: cap-aware typed local mean-field load LP."""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def distributions(c=3.0, K=6):
    from scipy.optimize import brentq
    rho = brentq(lambda x: 1.0-math.exp(-c*x)-x, 1e-12, 1.0)
    lam = c*rho
    nu2 = 1.0-math.exp(-lam)*(1.0+lam)
    nu_b = 1.0-math.exp(-lam)*(1.0+lam+lam*lam/2.0)
    poi = [math.exp(-lam)*lam**k/math.factorial(k) for k in range(K+1)]
    Q = [0.0 if k < 3 else poi[k]/nu_b for k in range(K+1)]
    R = [0.0 if k < 3 else poi[k-1]/nu2 for k in range(K+1)]
    zq=sum(Q); zr=sum(R); Q=[v/zq for v in Q]; R=[v/zr for v in R]
    r3=R[3]
    types=[(d,m) for d in range(3,K+1) for m in range(d+1)]
    pv=np.array([Q[d]*math.comb(d,m)*r3**m*(1-r3)**(d-m) for d,m in types])
    pe=np.array([R[d]*math.comb(d-1,m)*r3**m*(1-r3)**(d-1-m) for d,m in types])
    return {"rho":rho,"lambda":lam,"nu2":nu2,"nu_b":nu_b,"Q":Q,"R":R,
            "r3":r3,"types":types,"pv":pv,"pe":pe,"K":K,"c":c}


def count_vectors(groups, total):
    G=len(groups)
    counts=[0]*G
    def rec(g,left):
        if g==G-1:
            counts[g]=left
            yield tuple(counts)
            return
        for v in range(left+1):
            counts[g]=v
            yield from rec(g+1,left-v)
    yield from rec(0,total)


def typed_beta_and_cut(i, d, a, pe, need_cut=True):
    """Exact E min(1,sum-max) and a valid affine upper cut at the current a."""
    vals=[]; probs=[]; members=[]
    for j in range(len(a)):
        v=float(a[j])
        found=None
        for g,v0 in enumerate(vals):
            if abs(v-v0)<=1e-10:
                found=g; break
        if found is None:
            vals.append(v); probs.append(float(pe[j])); members.append([j])
        else:
            probs[found]+=float(pe[j]); members[found].append(j)
    G=len(vals)
    beta=0.0; const=0.0; coeff=np.zeros(len(a))
    for cnt in count_vectors(vals,d):
        prob=math.factorial(d)
        for g,c in enumerate(cnt):
            prob *= probs[g]**c/math.factorial(c)
        if prob==0.0:
            continue
        s=sum(cnt[g]*vals[g] for g in range(G))
        mx=max((vals[g] for g in range(G) if cnt[g]>0), default=0.0)
        y=s-mx
        beta += prob*min(1.0,max(0.0,y))
        if need_cut:
            theta=1.0 if y>=1.0-1e-12 else 0.0
            const += prob*theta
            if theta<0.5:
                jstar=next(g for g in range(G) if cnt[g]>0 and abs(vals[g]-mx)<=1e-10)
                for g in range(G):
                    if cnt[g]==0: continue
                    w=prob*(cnt[g]-(1 if g==jstar else 0))
                    for j in members[g]:
                        coeff[j]+=w
    return beta,const,coeff


def solve_typed(K=6,max_iter=40,tol=1e-9):
    D=distributions(3.0,K)
    types,pv,pe=D["types"],D["pv"],D["pe"]
    T=len(types); nx=T*(T+1)//2; nv=nx+T
    pair_id={}
    for i in range(T):
        for j in range(i,T): pair_id[(i,j)]=len(pair_id)
    def xid(i,j): return pair_id[(min(i,j),max(i,j))]
    c=np.zeros(nv)
    for i,(d,m) in enumerate(types):
        for j in range(T): c[xid(i,j)] += 0.5*pv[i]*d*pe[j]
    c[nx:]=-pv
    rows=[]; cols=[]; vals=[]; rhs=[]; rr=0
    for j in range(nv):
        rows.append(rr); cols.append(j); vals.append(1.0); rhs.append(1.0); rr+=1
    history=[]; best=(-1e9,None,None); t0=time.time()
    for it in range(max_iter):
        A=coo_matrix((vals,(rows,cols)),shape=(rr,nv)).tocsr()
        res=linprog(c,A_ub=A,b_ub=np.array(rhs),bounds=[(0.0,None)]*nv,method="highs")
        if not res.success: raise RuntimeError(res.message)
        x=res.x[:nx]; beta=res.x[nx:]
        B_ub=-float(res.fun); E_edge=float(np.dot(c[:nx],x))
        beta_exact=np.zeros(T); cuts=[]
        for i,(d,m) in enumerate(types):
            a=np.array([x[xid(i,j)] for j in range(T)])
            be,const,coef=typed_beta_and_cut(i,d,a,pe,True)
            beta_exact[i]=be
            row=np.zeros(nv); row[nx+i]=1.0
            for j in range(T): row[xid(i,j)] -= coef[j]
            cuts.append((row,const))
        B_exact=float(np.dot(pv,beta_exact)-E_edge)
        if B_exact>best[0]: best=(B_exact,x.copy(),beta_exact.copy())
        history.append({"iter":it,"B_upper":B_ub,"B_exact_at_primal":B_exact,
                        "decycling_upper":D["nu_b"]*B_ub,
                        "decycling_exact":D["nu_b"]*B_exact,
                        "constraints":rr,"sec":time.time()-t0})
        for row,const in cuts:
            nz=np.flatnonzero(np.abs(row)>1e-14)
            for j in nz:
                rows.append(rr); cols.append(int(j)); vals.append(float(row[j]))
            rhs.append(float(const)); rr+=1
        if it>0 and abs(history[-1]["B_upper"]-history[-2]["B_upper"])<tol: break
    return {"D":D,"history":history,"best_exact":best[0],
            "best_decycling_exact":D["nu_b"]*best[0],
            "last_decycling_upper":history[-1]["decycling_upper"],
            "last_decycling_exact":history[-1]["decycling_exact"],
            "variables":nv,"constraints":rr,"types":T,"seconds":time.time()-t0,
            "best_x":best[1],"best_beta":best[2]}


def main():
    K=int(sys.argv[1]) if len(sys.argv)>1 else 6
    out=solve_typed(K)
    slim={k:v for k,v in out.items() if k not in ("D","history","best_x","best_beta")}
    slim["history"]=out["history"][:5]+out["history"][-5:]
    slim["D"]={k:out["D"][k] for k in ("rho","lambda","nu2","nu_b","r3","K","c")}
    p=ROOT/f"decycling_results/finiten/r2494_typed_meanfield_k{K}.json"
    p.write_text(json.dumps(slim,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(slim,ensure_ascii=False),flush=True)


if __name__=="__main__": main()

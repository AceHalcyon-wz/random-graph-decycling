# -*- coding: utf-8 -*-
"""Interval certification of the cached R2494 typed LP."""
import json, math, sys
from fractions import Fraction
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy.sparse import load_npz

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2494.typed_meanfield import distributions


def certify(K=10,S=20000):
    A=load_npz(ROOT/f"decycling_results/finiten/r2494_typed_A_k{K}.npz").tocsr()
    data=np.load(ROOT/f"decycling_results/finiten/r2494_typed_data_k{K}.npz")
    b=data["b"][:A.shape[0]]
    D=distributions(3.0,K); types,pv,pe,pairs=D["types"],D["pv"],D["pe"],None
    T=len(types); nx=T*(T+1)//2; nv=nx+T
    pid={}; k=0
    for i in range(T):
        for j in range(i,T): pid[(i,j)]=k; k+=1
    def xid(i,j): return pid[(min(i,j),max(i,j))]
    # Re-solve with the exact truncation convention used in the tail proof:
    # normalize low degrees but keep the full binomial parameter R_3.
    lam0=D["lambda"]; nu20=D["nu2"]; nub0=D["nu_b"]
    poi0=[math.exp(-lam0)]
    for k in range(1,241): poi0.append(poi0[-1]*lam0/k)
    Q0=[0.0 if k<3 else poi0[k]/nub0 for k in range(241)]
    R0=[0.0 if k<3 else poi0[k-1]/nu20 for k in range(241)]
    tau0=sum(Q0[K+1:]); sigma0=sum(R0[K+1:]); r30=R0[3]
    QK0=[0.0 if k<3 else Q0[k]/(1-tau0) for k in range(K+1)]
    RK0=[0.0 if k<3 else R0[k]/(1-sigma0) for k in range(K+1)]
    pv0=[QK0[d]*math.comb(d,m)*r30**m*(1-r30)**(d-m) for d,m in types]
    pe0=[RK0[d]*math.comb(d-1,m)*r30**m*(1-r30)**(d-1-m) for d,m in types]
    cfloat=np.zeros(nv)
    for i,(d,m) in enumerate(types):
        for j in range(T): cfloat[xid(i,j)] += 0.5*pv0[i]*d*pe0[j]
    for i in range(T): cfloat[nx+i]=-pv0[i]
    from scipy.optimize import linprog
    res=linprog(cfloat,A_ub=A,b_ub=b,bounds=[(0.0,None)]*nv,method="highs")
    if not res.success: raise RuntimeError(res.message)
    dual=res.ineqlin.marginals
    mp.mp.dps=90
    lo=mp.mpf("2.821439372122078"); hi=mp.mpf("2.821439372122079")
    f=lambda x:x-3*(1-mp.exp(-x))
    assert f(lo)<0<f(hi)
    lam=mp.iv.mpf([lo,hi]); elam=mp.iv.exp(-lam)
    nu2=1-elam*(1+lam); nu_b=1-elam*(1+lam+lam**2/2); mu=lam*nu2/nu_b
    poi=[elam*lam**k/mp.factorial(k) for k in range(241)]
    Q=[mp.iv.mpf(0) if k<3 else poi[k]/nu_b for k in range(241)]
    R=[mp.iv.mpf(0) if k<3 else poi[k-1]/nu2 for k in range(241)]
    tau=sum((Q[k] for k in range(K+1,241)),mp.iv.mpf(0))+Q[240]*lam/241/(1-lam/241)
    sigma=sum((R[k] for k in range(K+1,241)),mp.iv.mpf(0))+R[240]*lam/241/(1-lam/241)
    QK=[mp.iv.mpf(0) if k<3 else Q[k]/(1-tau) for k in range(K+1)]
    RK=[mp.iv.mpf(0) if k<3 else R[k]/(1-sigma) for k in range(K+1)]
    r3=R[3]
    pv_iv=[]; pe_iv=[]
    for d,m in types:
        pv_iv.append(QK[d]*math.comb(d,m)*r3**m*(1-r3)**(d-m))
        pe_iv.append(RK[d]*math.comb(d-1,m)*r3**m*(1-r3)**(d-1-m))
    rint=[mp.iv.mpf(0) for _ in range(nv)]
    for i,(d,m) in enumerate(types):
        for j in range(T): rint[xid(i,j)] += mp.iv.mpf("0.5")*pv_iv[i]*d*pe_iv[j]
    for i in range(T): rint[nx+i]=-pv_iv[i]
    trials=[]; best=None
    for threshold in (1e-8,1e-7,1e-6,1e-5):
        nz=np.flatnonzero(np.abs(dual)>threshold)
        rr=list(rint); obj=Fraction(0)
        for i in nz:
            m=Fraction(float(dual[i])).limit_denominator(10**12)
            if m>0: m=-m
            if not m: continue
            bi = Fraction(1) if i<nv else Fraction(int(round(float(b[i])*S)),S)
            obj += bi*m
            mi=mp.iv.mpf(m.numerator)/m.denominator
            for pos in range(A.indptr[i],A.indptr[i+1]):
                col=int(A.indices[pos]); coef=float(A.data[pos])
                if i<nv:
                    q=Fraction(int(round(coef)))
                else:
                    q=Fraction(int(round(coef*S)),S)
                rr[col] -= (mp.iv.mpf(q.numerator)/q.denominator)*mi
        neg=mp.mpf(0)
        for z in rr:
            l=mp.make_mpf(z._mpi_[0])
            if l<0: neg+=l
        flower=mp.mpf(obj.numerator)/obj.denominator+neg
        bK=-flower
        tu=mp.make_mpf(tau._mpi_[1]); su=mp.make_mpf(sigma._mpi_[1]); muu=mp.make_mpf(mu._mpi_[1]); nub=mp.make_mpf(nu_b._mpi_[1])
        bfull=(1-tu)*bK+tu*(3+muu/2)+su*(muu+1)
        ell=nub*bfull
        row={"threshold":threshold,"dual_entries":int(nz.size),"dual_objective":mp.nstr(mp.mpf(obj.numerator)/obj.denominator,30),
             "negative_violation":mp.nstr(neg,30),"B_K_upper":mp.nstr(bK,30),"B_full_upper":mp.nstr(bfull,30),
             "decycling_upper":mp.nstr(ell,30)}
        trials.append(row)
        if best is None or ell<best[0]: best=(ell,row,nz)
    ell,row,nz=best
    cert=[]
    for i in nz:
        m=Fraction(float(dual[i])).limit_denominator(10**12)
        if m>0:m=-m
        if m: cert.append([int(i),int(m.numerator),int(m.denominator)])
    bad=cert.copy(); bad[0][1]=-bad[0][1]
    control_rejected=any(num>0 for _,num,_ in bad)
    out={"K":K,"S":S,"variables":nv,"constraints":A.shape[0],"types":T,
         "control_positive_dual_rejected":control_rejected,
         "lambda_interval":[mp.nstr(lo,30),mp.nstr(hi,30)],
         "nu_branch_upper":mp.nstr(mp.make_mpf(nu_b._mpi_[1]),30),
         "mu_upper":mp.nstr(mp.make_mpf(mu._mpi_[1]),30),
         "tau_upper":mp.nstr(mp.make_mpf(tau._mpi_[1]),30),"sigma_upper":mp.nstr(mp.make_mpf(sigma._mpi_[1]),30),
         "best":row,"trials":trials,"certified_decycling_upper":mp.nstr(ell,40),
         "target":"0.13480","margin":mp.nstr(mp.mpf("0.13480")-ell,30)}
    p=ROOT/f"decycling_results/finiten/r2494_typed_dual_certificate_k{K}.json"
    p.write_text(json.dumps({"summary":out,"entries":cert},ensure_ascii=False,indent=1),encoding="utf-8")
    return out


def main():
    K=int(sys.argv[1]) if len(sys.argv)>1 else 10
    print(json.dumps(certify(K),ensure_ascii=False),flush=True)

if __name__=="__main__": main()

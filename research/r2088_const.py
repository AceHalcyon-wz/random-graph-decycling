# -*- coding: utf-8 -*-
# R1699: fifth exact point (n=12,d=4) + no-free-parameter test of the 0-1 cut-matrix constraint
import sys, itertools, math, json
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from fractions import Fraction

EDGES={}
def edge_list(k):
    if k not in EDGES: EDGES[k]=[(i,j) for i in range(k) for j in range(i+1,k)]
    return EDGES[k]

def classes_of_H(k,d):
    E=edge_list(k); cnt={}
    for comb in itertools.combinations(range(len(E)),k):
        deg=[0]*k; par=list(range(k))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        ok=True
        for ei in comb:
            u,v=E[ei]; deg[u]+=1; deg[v]+=1
            if deg[u]>d or deg[v]>d: ok=False; break
            ru,rv=find(u),find(v)
            if ru!=rv: par[ru]=rv
        if not ok: continue
        ec={}; vc={}
        for ei in comb:
            u,v=E[ei]; r=find(u); ec[r]=ec.get(r,0)+1
        for a in range(k):
            r=find(a); vc[r]=vc.get(r,0)+1
        if any(ec[r]!=vc[r] for r in ec): continue
        t=tuple(sorted(deg)); cnt[t]=cnt.get(t,0)+1
    return cnt

def matcount_dense(k,R,d,B=6):
    powB=[B**a for a in range(k)]
    codes=[sum(powB[c] for c in S) for S in itertools.combinations(range(k),d)]
    size=B**k
    dense=np.zeros(size,dtype=np.int64); dense[0]=1
    for r in range(R):
        nz=np.nonzero(dense)[0]; c=dense[nz]
        nd=np.zeros(size,dtype=np.int64)
        for code in codes: nd[nz+code]+=c
        dense=nd
    return dense,powB

def pow_series(base,m,N):
    cur=[Fraction(0)]*N; cur[0]=Fraction(1)
    for _ in range(m):
        nxt=[Fraction(0)]*N
        for i in range(N):
            if cur[i]==0: continue
            for j in range(N-i):
                if base[j]==0: continue
                nxt[i+j]+=cur[i]*base[j]
        cur=nxt
    return cur

def W_egf(k,d):
    N=k+1
    T=[Fraction(0)]*N
    for it in range(400):
        one=[Fraction(1)]+T[1:]
        A=pow_series(one,d-1,N)
        fac=math.factorial(d-1)
        new=[Fraction(0)]*N
        for m in range(1,N): new[m]=A[m-1]/fac
        if new==T: break
        T=new
    one=[Fraction(1)]+T[1:]
    Aw=pow_series(one,d-2,N)
    facw=math.factorial(d-2)
    w=[Fraction(0)]*N
    for m in range(1,N): w[m]=Aw[m-1]/facw
    S=[Fraction(0)]*N; pw=[Fraction(0)]*N; pw[0]=Fraction(1)
    for l in range(1,N):
        nxt=[Fraction(0)]*N
        for i in range(N):
            if pw[i]==0: continue
            for j in range(N-i):
                if w[j]==0: continue
                nxt[i+j]+=pw[i]*w[j]
        pw=nxt
        if l>=3:
            for i in range(N): S[i]+=pw[i]/(2*l)
    tot=[Fraction(0)]*N; tot[0]=Fraction(1)
    term=[Fraction(1)]*N
    for m in range(1,N+1):
        nxt=[Fraction(0)]*N
        for i in range(N):
            if term[i]==0: continue
            for j in range(N-i):
                if S[j]==0: continue
                nxt[i+j]+=term[i]*S[j]
        term=[x/m for x in nxt]
        for i in range(N): tot[i]+=term[i]
    return tot[k]*math.factorial(k)

def dbld(x):
    p=1
    for i in range(1,x,2): p*=i
    return p

def point(d,n,G):
    k=n*d//(2*d-2); R=n-k; M=(d-2)*k
    dense,powB=matcount_dense(k,R,d,6)
    cnt=classes_of_H(k,d)
    nH=sum(cnt.values())
    fac=[math.factorial(x) for x in range(d+1)]
    Z=0; W1=0.0; Wmu=0.0
    Mf=math.factorial(M)
    sw=sx=sy=sxx=sxy=0.0
    for deg,c in cnt.items():
        r=[d-x for x in deg]
        code=sum(r[a]*powB[a] for a in range(k))
        nm=int(dense[code])
        pr=1
        for x in r: pr*=fac[x]
        wdet=1.0/pr
        W1+=c*wdet; Z+=c*nm
        mu=((d-1.0)/d)*sum(x*(x-1) for x in r)/(2.0*R)
        Wmu+=c*wdet*math.exp(-mu)
        if nm>0:
            z=math.log(nm*pr*(fac[d]**R)/Mf)
            sw+=c; sx+=c*mu; sy+=c*z; sxx+=c*mu*mu; sxy+=c*mu*z
    den=sw*sxx-sx*sx
    slope=(sw*sxy-sx*sy)/den if den!=0 else float('nan')
    icept=(sy-slope*sx)/sw
    EX=math.comb(n,k)*Z/G
    C=math.comb(n,k)
    pred0=C*(fac[d]**k)*Mf*W1/(math.pi*dbld(d*n))
    predmu=C*(fac[d]**k)*Mf*Wmu/(math.pi*dbld(d*n))
    res=dict(d=d,n=n,k=k,R=R,M=M,G=G,nH=nH,nclass=len(cnt),Z=Z,W1=W1,Wmu=Wmu,
             EX=EX,pred0=pred0,predmu=predmu,
             lnratio0=math.log(EX/pred0),lnratiomu=math.log(EX/predmu),
             loss=math.log(Mf*W1/Z),resid=math.log(Mf*W1/Z)-R*math.log(fac[d]),
             loss_mu=math.log(Mf*Wmu/Z),resid_mu=math.log(Mf*Wmu/Z)-R*math.log(fac[d]),
             slope=slope,icept=icept)
    return res

out=[]
for (d,n,G) in [(3,4,1),(4,6,15),(3,8,19355),(4,9,1024380),(4,12,480413921130)]:
    r=point(d,n,G); out.append(r)
    print(json.dumps({k:(round(v,10) if isinstance(v,float) else v) for k,v in r.items()},ensure_ascii=False))
json.dump(out,open('logs/r2088_const.json','w'))
print('EGF W(k=8,d=4) =',float(W_egf(8,4)))
print('EGF W(k=6,d=3) =',float(W_egf(6,3)))
print('CM ln E X (12,4) stored =',1.640307079361858,' -> EX =',math.exp(1.640307079361858))
EXs=out[-1]['EX']; EXc=math.exp(1.640307079361858)
print('Q(12) =',EXs/EXc)
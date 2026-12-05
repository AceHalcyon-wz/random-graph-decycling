# -*- coding: utf-8 -*-
# R1699: exact point (12,4) + six-point 0-1 residual table + exact Q(12)
import sys, itertools, math, json
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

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

def two_regular_count(m):
    # count labeled 2-regular graphs on m vertices
    from functools import lru_cache
    @lru_cache(None)
    def f(x):
        if x==0: return 1
        if x<3: return 0
        tot=0
        for L in range(3,x+1):
            # cycle on a chosen set of L containing vertex 0
            tot+=math.comb(x-1,L-1)*math.factorial(L-1)//2*f(x-L)
        return tot
    return f(m)

def point(d,n,G):
    k=n*d//(2*d-2); R=n-k; M=(d-2)*k
    dense,powB=matcount_dense(k,R,d,6)
    cnt=classes_of_H(k,d)
    nH=sum(cnt.values())
    fac=[math.factorial(x) for x in range(max(d+5,20))]
    Z=0; W1=0.0; Wmu=0.0; Mf=math.factorial(M)
    sw=sx=sy=sxx=sxy=0.0; cls=[]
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
            cls.append((deg,c,mu,z,nm))
    den=sw*sxx-sx*sx
    slope=(sw*sxy-sx*sy)/den if den!=0 else float('nan')
    icept=(sy-slope*sx)/sw
    EX=math.comb(n,k)*Z/G
    pred0=math.comb(n,k)*Mf*W1/(G*fac[d]**R)
    predmu=math.comb(n,k)*Mf*Wmu/(G*fac[d]**R)
    res=dict(d=d,n=n,k=k,R=R,M=M,G=G,nH=nH,nclass=len(cnt),Z=Z,W1=W1,Wmu=Wmu,
             EX=EX,pred0=pred0,predmu=predmu,
             lnratio0=math.log(EX/pred0),lnratiomu=math.log(EX/predmu),
             resid=math.log(Mf*W1/Z)-R*math.log(fac[d]),
             resid_mu=math.log(Mf*Wmu/Z)-R*math.log(fac[d]),
             slope=slope,icept=icept,
             lnEX_per_n=math.log(EX)/n)
    return res

pts=[(3,4,1),(4,6,15),(3,8,19355),(4,9,1024380),(5,8,None),(4,12,480413921130)]
out=[]
for (d,n,G) in pts:
    if G is None:
        assert d==5 and n==8
        G=two_regular_count(8)
        print('G(8,5) = #2-regular on 8 =',G)
    r=point(d,n,G); out.append(r)
    print(json.dumps({k:(round(v,10) if isinstance(v,float) else v) for k,v in r.items()}))
json.dump(out,open('logs/r2089_six.json','w'))
# exact Q(12)
EXc=math.exp(1.640307079361858)
Qs=[(12,out[-1]['EX']/EXc),(15,2.0174),(18,2.0624),(21,2.1162),(24,2.1536),(30,2.2273),(36,2.2785),(48,2.3763)]
print('Q(12) exact =',Qs[0][1])
print('Q(12) MC-based old = 1.9256 ; ratio',Qs[0][1]/1.9256)
import numpy as np
nv=np.array([1/math.sqrt(q[0]) for q in Qs]); lq=np.array([math.log(q[1]) for q in Qs])
A=np.vstack([np.ones_like(nv),nv]).T
coef,res_,rank,sv=np.linalg.lstsq(A,lq,rcond=None)
print('refit ln Q = a - b/sqrt(n):',coef,'Q_inf=',math.exp(coef[0]))
# also with old n=12 value
lq2=lq.copy(); lq2[0]=math.log(1.9256)
coef2,_,_,_=np.linalg.lstsq(A,lq2,rcond=None)
print('old fit:',coef2,'Q_inf=',math.exp(coef2[0]))
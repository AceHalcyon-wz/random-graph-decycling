# -*- coding: utf-8 -*-
# R1699 part 2: per-class Poisson structure lnP = -a mu - b mu^2 ; residual closure
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
head=open('research/r2089_six.py',encoding='utf-8').read().split('def point(')[0]
exec(head)

def classes(d,n,G):
    k=n*d//(2*d-2); R=n-k; M=(d-2)*k
    dense,powB=matcount_dense(k,R,d,6)
    cnt=classes_of_H(k,d)
    fac=[math.factorial(x) for x in range(max(d+5,20))]
    Mf=math.factorial(M); rows=[]
    for deg,c in cnt.items():
        r=[d-x for x in deg]
        code=sum(r[a]*powB[a] for a in range(k))
        nm=int(dense[code]); pr=1
        for x in r: pr*=fac[x]
        mu=((d-1.0)/d)*sum(x*(x-1) for x in r)/(2.0*R)
        P=(nm*pr*(fac[d]**R)/Mf) if nm>0 else 0.0
        if P>0: rows.append((c,mu,math.log(P),r,pr,nm))
    return dict(d=d,n=n,k=k,R=R,M=M,G=G,rows=rows,fac=fac,Mf=Mf,powB=powB)

res={}
for (d,n,G) in [(3,4,1),(4,6,15),(3,8,19355),(4,9,1024380),(5,8,3507),(4,12,480413921130)]:
    o=classes(d,n,G); res['%d_%d'%(d,n)]=o
    rows=o['rows']
    if len(rows)>=3:
        # weighted least squares: lnP = A*mu + B*mu^2 (weights = class counts)
        W=np.array([c for c,mu,lp,r,pr,nm in rows],float)
        X=np.array([[mu,mu*mu] for c,mu,lp,r,pr,nm in rows])
        y=np.array([lp for c,mu,lp,r,pr,nm in rows])
        A=X.T*W; b=X.T@(W*y)
        coef,_,_,_=np.linalg.lstsq(A,b,rcond=None)
        pred=X@coef
        rms=math.sqrt(float(np.sum(W*(y-pred)**2))/W.sum())
        print('d=%d n=%2d : lnP = %.4f mu + %.4f mu^2   rms=%.4f  nclass=%d'%(d,n,coef[0],coef[1],rms,len(rows)))
    else:
        coef=None; rms=None
        print('d=%d n=%2d : nclass=%d (no fit)'%(d,n,len(rows)))
    # residuals with exponent mu (a=1,b=0) and with fitted (a,b) if d==4 use global
    W1=0.0; Wmu=0.0; Z=0; nH=sum(1 for _ in [])
    # recompute Z and weighted sums over ALL classes (including P=0 ones)
    dens=dense=None
    o['coef']=None if coef is None else [float(coef[0]),float(coef[1])]
    o['rms']=rms
json.dump({k:{kk:(vv if kk not in ('powB',) else None) for kk,vv in v.items()} for k,v in res.items()},open('logs/r2089_fit.json','w'))
# now residual closure using per-d fitted (a,b)
print()
print('=== residual closure with exponent a*mu+b*mu^2 (a,b fitted per point where possible) ===')
fit={(4,9):None,(4,12):None,(3,8):None}
for key,o in res.items():
    d,n=o['d'],o['n']; k=o['k']; R=o['R']; M=o['M']; G=o['G']; fac=o['fac']; Mf=o['Mf']; powB=o['powB']
    cnt=classes_ofH=None
    # re-enumerate classes (cheap except (12,4))
    cnt=classes_of_H(k,d)
    dense,_=matcount_dense(k,R,d,6)
    Z=0; W1=0.0; Wmu=0.0; Wq=0.0
    a=1.0; b=0.0
    if o['coef'] is not None: a,b=o['coef']
    for deg,c in cnt.items():
        r=[d-x for x in deg]
        code=sum(r[x]*powB[x] for x in range(k))
        nm=int(dense[code]); pr=1
        for x in r: pr*=fac[x]
        Z+=c*nm; W1+=c/pr
        mu=((d-1.0)/d)*sum(x*(x-1) for x in r)/(2.0*R)
        Wmu+=c/pr*math.exp(-mu)
        Wq+=c/pr*math.exp(-(a*mu+b*mu*mu))
    EX=math.comb(n,k)*Z/G
    r0=math.log(Mf*W1/Z)-R*math.log(fac[d])
    r1=math.log(Mf*Wmu/Z)-R*math.log(fac[d])
    r2=math.log(Mf*Wq/Z)-R*math.log(fac[d])
    print('d=%d n=%2d R=%d : resid(a=1,b=0)=%8.4f  resid(mu only)=%8.4f  resid(a=%.3f,b=%.3f)=%8.4f   EX=%.8f'%(d,n,R,r0,r1,a,b,r2,EX))
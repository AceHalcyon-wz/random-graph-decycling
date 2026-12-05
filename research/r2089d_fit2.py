# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
head=open('research/r2089_six.py',encoding='utf-8').read().split('def point(')[0]
exec(head)

PTS=[(3,4,1),(4,6,15),(3,8,19355),(4,9,1024380),(5,8,3507),(4,12,480413921130)]
print('=== per-point quadratic fit of lnP(no double) = a*mu + b*mu^2 ===')
coefs={}
for (d,n,G) in PTS:
    k=n*d//(2*d-2); R=n-k; M=(d-2)*k
    dense,powB=matcount_dense(k,R,d,6)
    cnt=classes_of_H(k,d)
    fac=[math.factorial(x) for x in range(max(d+5,20))]
    Mf=math.factorial(M)
    rows=[]
    for deg,c in cnt.items():
        r=[d-x for x in deg]
        code=sum(r[a]*powB[a] for a in range(k))
        nm=int(dense[code]); pr=1
        for x in r: pr*=fac[x]
        mu=((d-1.0)/d)*sum(x*(x-1) for x in r)/(2.0*R)
        P=(nm*pr*(fac[d]**R)/Mf)
        if P>0: rows.append((c,mu,math.log(P)))
    coef=[1.0,0.0]; rms=float('nan')
    if len(rows)>=3 and max(r[1] for r in rows)>0:
        W=np.array([r[0] for r in rows],float)
        X=np.array([[r[1],r[1]*r[1]] for r in rows])
        y=np.array([r[2] for r in rows])
        sw=np.sqrt(W)
        coef,_,_,_=np.linalg.lstsq(X*sw[:,None],y*sw,rcond=None)
        pred=X@coef
        rms=math.sqrt(float(np.sum(W*(y-pred)**2))/W.sum())
        print('d=%d n=%2d R=%d nclass=%2d : a=%.4f b=%.4f rms=%.4f'%(d,n,R,len(rows),coef[0],coef[1],rms))
    else:
        print('d=%d n=%2d R=%d nclass=%2d : no fit'%(d,n,R,len(rows)))
    coefs[(d,n)]=[float(coef[0]),float(coef[1]),rms]
    # residual closure
    Z=0; W1=0.0; Wmu=0.0; Wq=0.0
    a,b=coefs[(d,n)][0],coefs[(d,n)][1]
    for deg,c in cnt.items():
        r=[d-x for x in deg]
        code=sum(r[x]*powB[x] for x in range(k))
        nm=int(dense[code]); pr=1
        for x in r: pr*=fac[x]
        Z+=c*nm; W1+=c/pr
        mu=((d-1.0)/d)*sum(x*(x-1) for x in r)/(2.0*R)
        Wmu+=c/pr*math.exp(-mu); Wq+=c/pr*math.exp(-(mu+b*mu*mu))
    EX=math.comb(n,k)*Z/G
    r0=math.log(Mf*W1/Z)-R*math.log(fac[d])
    r1=math.log(Mf*Wmu/Z)-R*math.log(fac[d])
    r2=math.log(Mf*Wq/Z)-R*math.log(fac[d])
    print('   resid: plain=%8.4f  exp(-mu)=%8.4f  exp(-mu-b mu^2)=%8.4f   EX=%.9f'%(r0,r1,r2,EX))
json.dump({'coefs':{'%d_%d'%k:v for k,v in coefs.items()}},open('logs/r2089_fit.json','w'))
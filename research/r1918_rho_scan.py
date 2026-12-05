# -*- coding: utf-8 -*-
# r1918: density scan of exact CM RAW second-moment ratio  ratio = E[X^2]/E[X]^2, X=I(G,m), m=rho*n
import numpy as np, math, json, time
from scipy.special import gammaln as LG
def ratio(d,n,m):
    tot=LG(d*n+1.0)-(d*n/2.0)*math.log(2.0)-LG(d*n/2.0+1.0)
    lnC=lambda a,b: LG(a+1.0)-LG(b+1.0)-LG(a-b+1.0)
    logs=[]
    for s in range(m+1):
        N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
        if N4<0: continue
        need=N1+N2+N3-N4
        xlo=max(0,-(-need//2)); xhi=min(N1,N3)
        if xhi<xlo: continue
        x=np.arange(xlo,xhi+1,dtype=np.float64)
        e44=(N4-N1-N2-N3+2*x)/2.0
        lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
            -LG(x+1.0)-LG(N1-x+1.0)-LG(N2+1.0)-LG(N3-x+1.0)
            -(e44*math.log(2.0)+LG(e44+1.0)))
        mx=lc.max(); lcx=mx+math.log(np.exp(lc-mx).sum())
        lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
        logs.append(lnN+lcx-tot)
    logs=np.array(logs); mx=logs.max()
    lnEX2=mx+math.log(np.exp(logs-mx).sum())
    # single-set log mean from s=m term
    s=m; N2=d*m; N4=d*(n-m); e44=(N4-N2)/2.0
    lc=LG(N2+1.0)+LG(N4+1.0)-LG(N2+1.0)-(e44*math.log(2.0)+LG(e44+1.0))
    lnEX=lnC(n,m)+lc-tot
    return lnEX, math.exp(lnEX2-2.0*lnEX)
res={}
for d,rhos in [(4,[0.15,0.22,0.28,1/3,0.38,0.44]),(3,[0.15,0.20,0.25,0.30])]:
    for rho in rhos:
        row=[]
        for n in [2000,4000,8000]:
            m=int(round(rho*n))
            t=time.time(); lnEX,r=ratio(d,n,m)
            row.append((n,m,r-1)); print('d=%d rho=%.4f n=%5d m=%4d lnEX=%.3f ratio-1=%.9f (%.1fs)'%(d,rho,n,m,lnEX,r-1,time.time()-t),flush=True)
        res['%d/%.6f'%(d,rho)]=row
        # est limit by 1/n extrapolation
        (n1,m1,y1),(n2,m2,y2),(n3,m3,y3)=row
        A=(y3*(1/n2-1/n1)-y1*(1/n3-1/n2))/((1/n2-1/n1)-(1/n3-1/n2))
        print('   -> two-point 1/n extrap A=%.6f'%A,flush=True)
json.dump(res,open('logs/r1918_rho.json','w'))

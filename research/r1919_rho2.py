# -*- coding: utf-8 -*-
# r1919: density scan v2 (log-domain ratio), d=3 and d=4
import numpy as np, math, json, time
from scipy.special import gammaln as LG
def lratio(d,n,m):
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
    s=m; N2=d*m; N4=d*(n-m); e44=(N4-N2)/2.0
    lc=LG(N2+1.0)+LG(N4+1.0)-LG(N2+1.0)-(e44*math.log(2.0)+LG(e44+1.0))
    lnEX=lnC(n,m)+lc-tot
    return lnEX, lnEX2-2.0*lnEX
res=[]
for d,rhos,ns in [(3,[0.10,0.15,0.20,0.25,0.25,0.28],[2000,4000,8000]),
                  (4,[0.05,0.10,0.18,0.25,0.31,0.35,0.36],[2000,4000,8000])]:
    for rho in rhos:
        row=[]
        for n in ns:
            m=int(round(rho*n))
            t=time.time(); lnEX,lr=lratio(d,n,m)
            row.append([n,m,lnEX,lr])
            print('d=%d rho=%.4f n=%5d m=%4d lnEX=%12.3f ln(ratio-1)=%12.6f ratio=%.6g (%.1fs)'%(d,rho,n,m,lnEX,lr,math.exp(lr),time.time()-t),flush=True)
        res.append([d,rho,row])
json.dump(res,open('logs/r1919_rho2.json','w'))
print('done')

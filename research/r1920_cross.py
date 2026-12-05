# -*- coding: utf-8 -*-
# r1920: is ratio-1 == 1 exactly at rho=1/3 (d=4)? local crossing test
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
    return lnEX2-2.0*lnEX
res={}
for n in [6000,12000,24000]:
    row=[]
    for k in [0.3300,0.3320,0.3330,1/3,0.3340,0.3350,0.3360]:
        m=int(round(k*n))
        t=time.time(); lr=lratio(4,n,m)
        row.append([k,m,float(lr)])
        print('n=%6d rho=%.5f m=%5d ln(ratio-1)=%+.8f ratio-1=%.8f (%.1fs)'%(n,k,m,lr,math.exp(lr),time.time()-t),flush=True)
    res[n]=row
json.dump(res,open('logs/r1920_cross.json','w'))

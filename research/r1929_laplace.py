# -*- coding: utf-8 -*-
# r1929: Laplace/Hessian evaluation of the O(1) second-moment constant at the typical-overlap saddle
import numpy as np, math, json, time
from scipy.special import gammaln as LG
def parts(d,n,m):
    tot=LG(d*n+1.0)-(d*n/2.0)*math.log(2.0)-LG(d*n/2.0+1.0)
    lnC=lambda a,b: LG(a+1.0)-LG(b+1.0)-LG(a-b+1.0)
    # single-condition count (s=m)
    N2=d*m; N4=d*(n-m); e44=(N4-N2)/2.0
    lc1=LG(N2+1.0)+LG(N4+1.0)-LG(N2+1.0)-(e44*math.log(2.0)+LG(e44+1.0))
    A1lc=lnC(n,m)+lc1-tot
    return tot,lnC,A1lc
def lnA_terms(d,n,m,s,x):
    """exact ln(count) for profile (s,x); returns None if infeasible"""
    N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
    if N4<0: return None
    e13=float(x); e14=N1-e13; e24=float(N2); e34=N3-e13
    e44=(N4-e14-e24-e34)/2.0
    if min(e13,e14,e24,e34,e44)<-1e-9: return None
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(e13+1.0)-LG(e14+1.0)-LG(e24+1.0)-LG(e34+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    return lc
def exact_ratio(d,n,m):
    tot,lnC,A1lc=parts(d,n,m)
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
        logs.append(lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)+lcx-tot)
    logs=np.array(logs); mx=logs.max()
    lnEX2=mx+math.log(np.exp(logs-mx).sum())
    return lnEX2-2.0*A1lc
def laplace_ratio(d,n,m,rho):
    tot,lnC,A1lc=parts(d,n,m)
    s0=int(round(rho*rho*n)); x0=int(round(d*rho*rho*n))
    # locate integer peak of lnA over grid then local refine
    best=(-1e300,s0,x0)
    for s in range(max(1,s0-30),min(m,s0+31)+1):
        N1,N3=d*(m-s),d*(m-s)
        xlo=max(0,int(math.ceil((2*N1+d*s-d*(n-2*m+s))/2.0))); xhi=min(N1,d*s)
        for x in range(max(xlo,x0-60),min(xhi,x0+60)+1):
            lc=lnA_terms(d,n,m,s,x)
            if lc is not None and lc>best[0]: best=(lc,s,x)
    lc0,s1,x1=best
    lcS=lnA_terms(d,n,m,s1,math.floor(s1)+0)  # exact
    lnNs=lnC(n,m)+lnC(m,s1)+lnC(n-m,m-s1)
    # Hessian of lnA (including lnN_s part) via central differences, step h=1 and h=2 check
    def lnAtot(s,x):
        if s<0 or s>m: return -1e300
        N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
        if N4<0: return -1e300
        need=N1+N2+N3-N4
        if x<max(0,-(-need//2)) or x>min(N1,N3): return -1e300
        lc=lnA_terms(d,n,m,s,x)
        if lc is None: return -1e300
        return lc+lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
    h=1.0
    f00=lnAtot(s1,x1)
    fsp=lnAtot(s1+1,x1); fsm=lnAtot(s1-1,x1)
    fxp=lnAtot(s1,x1+1); fxm=lnAtot(s1,x1-1)
    fpp=lnAtot(s1+1,x1+1); fpm=lnAtot(s1+1,x1-1); fmp=lnAtot(s1-1,x1+1); fmm=lnAtot(s1-1,x1-1)
    Hss=(fsp-2*f00+fsm)/h**2; Hxx=(fxp-2*f00+fxm)/h**2
    Hsx=(fpp-fpm-fmp+fmm)/(4.0*h*h)
    det=Hss*Hxx-Hsx*Hsx
    lnSumL=f00+math.log(2.0*math.pi)-0.5*math.log(det)
    return lnSumL-tot-2.0*A1lc, (s1,x1,lc0,Hss,Hxx,Hsx,det)
jobs=[(4,1/3,[1500,3000,6000]), (4,0.25,[2000,4000]), (3,0.4,[1600,3200]), (3,0.25,[3000]), (5,0.3,[1000,2000])]
out=[]
for d,rho,ns in jobs:
    for n in ns:
        m=int(round(rho*n)); t=time.time()
        lr=exact_ratio(d,n,m); lp,info=laplace_ratio(d,n,m,rho)
        print('d=%d rho=%.4f n=%5d m=%4d exact ratio=%.8f Laplace=%8.5f  (peak s=%d x=%d detH=%.4g %.1fs)'%(
            d,rho,n,m,math.exp(lr),math.exp(lp),info[0],info[1],info[6],time.time()-t),flush=True)
        out.append(dict(d=d,rho=rho,n=n,m=m,ratio=math.exp(lr),laplace=math.exp(lp),peak=info[:2],det=info[6]))
json.dump(out,open('logs/r1929_laplace.json','w'),indent=1)
print('=== component check d=4 rho=1/3 n=1500 ===')
tot,lnC,A1lc=parts(4,1500,500)
lp,info=laplace_ratio(4,1500,500,1/3)
lr=exact_ratio(4,1500,500)
print('  tot=%.3f A1lc=%.3f  lr=%.6f lp=%.6f peak=%s'%(tot,A1lc,lr,lp,info[:2]))
print('done')

# -*- coding: utf-8 -*-
# r1929b: Laplace/Hessian constant with correct full-range saddle search
import numpy as np, math, json, time
from scipy.special import gammaln as LG
def lc_vec(d,n,m,s):
    N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
    if N4<0: return None,None,None
    need=N1+N2+N3-N4
    xlo=max(0,-(-need//2)); xhi=min(N1,N3)
    if xhi<xlo: return None,None,None
    x=np.arange(xlo,xhi+1,dtype=np.float64)
    e44=(N4-N1-N2-N3+2*x)/2.0
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(x+1.0)-LG(N1-x+1.0)-LG(N2+1.0)-LG(N3-x+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    i=int(np.argmax(lc)); return lc, xlo, i
def setup(d,n,m):
    tot=LG(d*n+1.0)-(d*n/2.0)*math.log(2.0)-LG(d*n/2.0+1.0)
    lnC=lambda a,b: LG(a+1.0)-LG(b+1.0)-LG(a-b+1.0)
    N2=d*m; N4=d*(n-m); e44=(N4-N2)/2.0
    lc1=LG(N2+1.0)+LG(N4+1.0)-LG(N2+1.0)-(e44*math.log(2.0)+LG(e44+1.0))
    A1lc=lnC(n,m)+lc1-tot
    return tot,lnC,A1lc
def lnA_terms(d,n,m,s,x):
    N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
    if N4<0: return None
    e13=float(x); e14=N1-e13; e24=float(N2); e34=N3-e13
    e44=(N4-e14-e24-e34)/2.0
    if min(e13,e14,e24,e34,e44)<-1e-9: return None
    return (LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(e13+1.0)-LG(e14+1.0)-LG(e24+1.0)-LG(e34+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
def exact_ratio(d,n,m):
    tot,lnC,A1lc=setup(d,n,m)
    logs=[]
    for s in range(m+1):
        lc,xlo,i=lc_vec(d,n,m,s)
        if lc is None: continue
        mx=float(lc.max()); lcx=mx+math.log(np.exp(lc-mx).sum())
        logs.append(lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)+lcx-tot)
    logs=np.array(logs); mx=logs.max()
    return float(mx+math.log(np.exp(logs-mx).sum())-2.0*A1lc)
def laplace(d,n,m,rho):
    tot,lnC,A1lc=setup(d,n,m)
    s0=int(round(rho*rho*n))
    best=(-1e300,None)
    for s in range(max(1,s0-40),min(m,s0+41)):
        lc,xlo,i=lc_vec(d,n,m,s)
        if lc is None: continue
        val=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)+float(lc[i])
        if val>best[0]: best=(val,(s,int(xlo)+i,float(lc[i])))
    lc0,(s1,x1,x1lc)=best
    def lnAtot(s,x):
        if s<1 or s>m: return -1e300
        N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
        if N4<0: return -1e300
        lc=lnA_terms(d,n,m,s,x)
        if lc is None: return -1e300
        return lc+lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
    f00=lnAtot(s1,x1)
    Hss=lnAtot(s1+1,x1)-2*f00+lnAtot(s1-1,x1)
    Hxx=lnAtot(s1,x1+1)-2*f00+lnAtot(s1,x1-1)
    Hsx=(lnAtot(s1+1,x1+1)-lnAtot(s1+1,x1-1)-lnAtot(s1-1,x1+1)+lnAtot(s1-1,x1-1))/4.0
    det=Hss*Hxx-Hsx*Hsx
    lnSum=f00+math.log(2.0*math.pi)-0.5*math.log(det)
    return lnSum-tot-2.0*A1lc,(s1,x1,f00,Hss,Hxx,Hsx,det)
jobs=[(4,1/3,[1500,3000,6000]),(4,0.25,[2000,4000]),(3,2/5,[1600,3200]),(3,0.25,[3000]),(5,0.3,[1000,2000])]
out=[]
for d,rho,ns in jobs:
    for n in ns:
        m=int(round(rho*n)); t=time.time()
        lr=exact_ratio(d,n,m); lp,info=laplace(d,n,m,rho)
        print('d=%d rho=%.4f n=%5d m=%4d exact=%.7f Laplace=%9.5f peak(s=%d,x=%d) Hss=%.4f Hxx=%.5f Hsx=%.6f det=%.4g (%.1fs)'%(
            d,rho,n,m,math.exp(lr),math.exp(lp),info[0],info[1],info[3],info[4],info[5],info[6],time.time()-t),flush=True)
        out.append(dict(d=d,rho=rho,n=n,m=m,exact=math.exp(lr),laplace=math.exp(lp),peak=info[:2],hess=info[3:6],det=info[6]))
json.dump(out,open('logs/r1929b_laplace.json','w'),indent=1)
print('done')

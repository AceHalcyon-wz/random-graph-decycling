# -*- coding: utf-8 -*-
# r1927c: rho_div by scanning high-branch rate, then brentq on bracketed sign change
import math, json, numpy as np
from scipy.special import gammaln as LG
from scipy.optimize import minimize_scalar, brentq
Hb=lambda x: 0.0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
def fphi(d,rho,sig,xi,N=1000000.0):
    nu1=rho*(1-sig); nu2=sig*rho; nu3=nu1; nu4=1-rho*(2-sig)
    if nu1<-1e-15 or nu2<-1e-15 or nu4<-1e-15: return None
    N1,N2,N3,N4=d*nu1*N,d*nu2*N,d*nu3*N,d*nu4*N
    e13=xi*N; e14=N1-e13; e34=N3-e13; e24=N2; e44=(N4-e14-e24-e34)/2.0
    if min(e13,e14,e34,e44)<-1e-9*N: return None
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(e13+1.0)-LG(e14+1.0)-LG(e24+1.0)-LG(e34+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    M=d*N
    tot=LG(M+1.0)-(M/2.0)*math.log(2.0)-LG(M/2.0+1.0)
    return (lc-tot)/N
def xb(d,rho,sig): return max(0.0,d*(4*rho-2*sig*rho-1)/2.0), d*rho*(1-sig)
def best_xi(d,rho,sig):
    lo,hi=xb(d,rho,sig)
    if hi<lo-1e-12: return None
    if hi-lo<=1e-12:
        v=fphi(d,rho,sig,0.5*(lo+hi)); return None if v is None else (0.5*(lo+hi),v)
    f=lambda x:(lambda v:1e9 if v is None else -v)(fphi(d,rho,sig,x))
    r=minimize_scalar(f,bounds=(lo,hi),method='bounded',options=dict(xatol=1e-13))
    v=fphi(d,rho,sig,r.x); return None if v is None else (r.x,v)
def F(d,rho,sig):
    b=best_xi(d,rho,sig)
    if b is None: return None
    g=b[1]+rho*Hb(sig)+(1-rho)*Hb(rho*(1-sig)/(1-rho))
    return g-Hb(rho)-2.0*fphi(d,rho,1.0,0.0), b[0]
def high_branch_rate(d,rho,npts=120):
    lo=max(1e-9,(2*rho-1)/rho+1e-9)
    xs=np.linspace(rho+0.02 if rho+0.02>lo else lo,1.0,npts)
    vals=[]
    for s in xs:
        v=F(d,rho,s); vals.append(-1e18 if v is None else v[0])
    best=None
    for i in range(1,len(xs)-1):
        if vals[i]>=vals[i-1] and vals[i]>=vals[i+1]:
            r=minimize_scalar(lambda s:-F(d,rho,s)[0],bounds=(xs[i-1],xs[i+1]),method='bounded',options=dict(xatol=1e-14))
            v=F(d,rho,r.x)
            if v and (best is None or v[0]>best[1]): best=(r.x,v[0],v[1])
    return best
out={}
print('=== high-branch rate scan ===')
for d,guess in [(4,0.366),(3,0.4135),(5,0.3166),(6,0.3094)]:
    grid=np.linspace(guess-0.04,guess+0.03,29)
    rows=[]
    prev=None
    for rho in grid:
        b=high_branch_rate(d,rho)
        rows.append((rho,b))
        print('  d=%d rho=%.4f -> %s'%(d,rho,('sigma=%.5f rate=%.3e xi=%.5f'%(b[0],b[1],b[2])) if b else 'none'),flush=True)
    # bracket
    lo_b=hi_b=None
    for i in range(1,len(rows)):
        r0,b0=rows[i-1]; r1,b1=rows[i]
        v0=0.0 if b0 is None else b0[1]; v1=0.0 if b1 is None else b1[1]
        if v0<0<=v1: lo_b,hi_b=r0,r1; break
    if lo_b is None:
        print('  d=%d NO BRACKET'%d,flush=True); out['rhodiv_%d'%d]=None; continue
    def hb(r):
        b=high_branch_rate(d,r); return 0.0 if b is None else b[1]
    root=brentq(hb,lo_b,hi_b,xtol=1e-8)
    b=high_branch_rate(d,root)
    print('  >>> d=%d rho_div=%.7f  high: sigma*=%.5f xi*=%.5f rate=%.2e'%(d,root,b[0],b[2],b[1]),flush=True)
    out['rhodiv_%d'%d]=dict(root=root,sigma=b[0],xi=b[2],rate=b[1])
print('=== near-threshold d=4 ===')
tab=[]
for rho in (0.34,0.35,0.355,0.36,0.362,0.364,0.365,0.3655,0.366,0.3663,0.3666,0.367,0.368,0.37,0.375):
    b=high_branch_rate(4,rho); s0=F(4,rho,rho)
    row=dict(rho=rho,typ=F(4,rho,rho)[0],high=dict(sigma=b[0],rate=b[1],xi=b[2]) if b else None)
    tab.append(row)
    print('  rho=%.4f typF=%.2e | high sigma=%.4f rate=%.3e'%(rho,row['typ'],b[0] if b else -1,b[1] if b else -1),flush=True)
out['tab4']=tab
for d in (3,5,6):
    v=out.get('rhodiv_%d'%d)
    if not v: continue
    rd=v['root']
    for rho in (rd-0.01,rd-0.003,rd,rd+0.003,rd+0.01):
        b=high_branch_rate(d,rho)
        print('  d=%d rho=%.4f high sigma=%.4f rate=%.3e'%(d,rho,b[0] if b else -1,b[1] if b else -1),flush=True)
json.dump(out,open('logs/r1927c_trans.json','w'),indent=1,default=str)
print('done')

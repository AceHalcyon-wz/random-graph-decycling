# -*- coding: utf-8 -*-
import sys, math, json, time
from math import lgamma, log, exp, sqrt
sys.stdout.reconfigure(encoding='utf-8')
LOG2=log(2.0)
def log_dfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LOG2-lgamma(mm/2+1)
def lse(vals):
    m=max(vals); return m+log(sum(exp(v-m) for v in vals))
def logQ(n,d,m,t,jret=False):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=s1; s0=d*R
    if s1<0 or s0<0 or R<0: return None
    jlo=max(0,(s1+s2+s3-s0+1)//2); jhi=min(s1,s3)
    vals=[];js=[]
    for j in range(jlo,jhi+1):
        Rj=s1+s2+s3-2*j
        if (s0-Rj)%2: continue
        vals.append(lgamma(s1+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s1-j+1)-lgamma(s3-j+1)
                    +lgamma(s0+1)-lgamma(s0-Rj+1)+log_dfact(s0-Rj)); js.append(j)
    if not vals: return None
    mx=max(vals); i=vals.index(mx); tot=mx+log(sum(exp(v-mx) for v in vals))-log_dfact(d*n)
    return (tot,js[i]) if jret else tot
def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
def alpha(d): return d/(2.0*d-2.0)
def rinf(d):
    a=alpha(d); b=1-a
    return -(d*b*LOG2 + d*a*log(d*a) - d*a + 0.5*d*log(0.5*d) - 0.5*d - a*log(a) + a - d*log(d) + d)
def asymQ(n,d,m,t,j):
    """log Q(t) full asymptotic at fixed j (should match exact to O(1))"""
    tau=t/n; w=j/n; b=m/n
    sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    v  = 2*sig*n*Hf(w/sig) - log(2*math.pi*sig*n*(w/sig)*(1-w/sig))
    v += w*n*log(w*n) - w*n + 0.5*log(2*math.pi*w*n)
    v += rho*n*Hf(r/rho) - 0.5*log(2*math.pi*rho*n*(r/rho)*(1-r/rho))
    v += r*n*log(r*n) - r*n + 0.5*log(2*math.pi*r*n)
    v += 0.5*lam*n*(log(lam*n)-1) + 0.5*LOG2
    v += -0.5*d*n*(log(d*n)-1) - 0.5*LOG2
    return v
def analyze(n,d,verbose=False):
    k=(d*n)//(2*d-2); m=n-k
    logEX=(lgamma(n+1)-lgamma(m+1)-lgamma(k+1))+(lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m))-log_dfact(d*n)
    terms=[]
    for t in range(0,m+1):
        if n-2*m+t<0: continue
        r=logQ(n,d,m,t,jret=True)
        if r is None: continue
        lq,j=r
        lNt=(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
        terms.append((t,j,lNt+lq))
    lmax=max(x[2] for x in terms)
    logEX2=lmax+log(sum(exp(x[2]-lmax) for x in terms))
    wts=[exp(x[2]-lmax) for x in terms]; S=sum(wts); wts=[x/S for x in wts]
    tmean=sum(x[0]*p for x,p in zip(terms,wts)); tvar=sum((x[0]-tmean)**2*p for x,p in zip(terms,wts))
    peak=max(terms,key=lambda x:x[2])
    return dict(n=n,d=d,k=k,m=m,logEX=logEX,logEX2=logEX2,ratio=exp(logEX2-2*logEX),
                lnratio_per_n=(logEX2-2*logEX)/n, logEX2_per_n=logEX2/n,
                tmean=tmean,tsd=sqrt(tvar),tpeak=peak[0],tpeak_j=peak[1],peakval=peak[2])
jobs=[(3,200),(3,400),(3,800),(4,300),(4,600),(4,1200),(5,120),(5,240),(5,480),(6,60),(6,120),(6,240)]
t0=time.time(); out=[]
for d,n in jobs:
    rec=analyze(n,d); out.append(rec)
    a=alpha(d); b=1-a
    print('d=%d n=%4d  logEX2/n=%.6f  lnratio/n=%.6f ratio=%.5f  t/n=%.4f sd/n=%.5f peak/n=%.4f j/n=%.4f [%.1fs]'%(
        d,n,rec['logEX2_per_n'],rec['lnratio_per_n'],rec['ratio'],rec['tmean']/n,rec['tsd']/n,rec['tpeak']/n,rec['tpeak_j']/n,time.time()-t0),flush=True)
json.dump(out,open('logs/r1803_exact_bign.json','w'),indent=1)
print('DONE %.1fs'%(time.time()-t0))

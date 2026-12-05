# -*- coding: utf-8 -*-
import sys, math, json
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
def psi(d,tau,w):
    a=alpha(d); b=1-a
    sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    if sig<=1e-12 or rho<=1e-12 or r<=1e-12 or lam<=1e-12: return -1e9
    if w<=0 or w>=sig: 
        t1 = 2*sig*Hf(w/sig) if 0<w<sig else 0.0
    else:
        t1 = 2*sig*Hf(w/sig)
    t2 = (w*log(w)-w) if w>0 else 0.0
    t3 = rho*Hf(r/rho) + r*log(r) - r
    t4 = 0.5*lam*(log(lam)-1)
    t5 = -0.5*d*(log(d)-1)
    ent = Hf(b) + b*Hf(tau/b) + (1-b)*Hf((b-tau)/(1-b))
    return ent + t1 + t2 + t3 + t4 + t5
def maxpsi(d,ntau=400,nw=600):
    a=alpha(d); b=1-a
    best=(-1e9,None,None)
    for i in range(1,ntau):
        tau=b*i/ntau
        # feasible w range: w>=max(0, sig-(rho-d*tau)/2 ... ) from Rj<=s0 ; and w<=sig
        sig=d*(b-tau); rho=d*(1-2*b+tau)
        wlo=max(1e-9, sig-(rho-d*tau)/2.0, (2*sig+d*tau-rho)/2.0)
        whi=min(sig,(2*sig+d*tau)/2.0)
        if whi<=wlo: continue
        for k in range(1,nw):
            w=wlo+(whi-wlo)*k/nw
            v=psi(d,tau,w)
            if v>best[0]: best=(v,tau,w)
    return best
print('--- zeroth-order variational problem: max psi vs 2(H(b)-r_inf) ---')
rows=[]
for d in range(3,9):
    v,tau,w=maxpsi(d)
    a=alpha(d); b=1-a
    two=2*(Hf(b)-rinf(d))
    print('d=%d  maxPsi=%.6f  loc(tau=%.4f,w=%.4f)  2(H-rinf)=%.6f  diff=%+.6f   (b=%.4f b^2=%.4f)'%(d,v,tau,w,two,v-two,b,b*b))
    rows.append(dict(d=d,maxPsi=v,tau=tau,w=w,two=two,diff=v-two,b=b,rinf=rinf(d)))
json.dump(rows,open('logs/r1802_psi.json','w'),indent=1)

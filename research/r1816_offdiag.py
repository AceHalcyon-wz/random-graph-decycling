# -*- coding: utf-8 -*-
"""R1660 prep: off-diagonal saddle prefactor K'_d for d=5,6; compare with exact ratio(n)."""
import sys, json
from math import lgamma, log, exp, pi, sqrt
sys.stdout.reconfigure(encoding='utf-8')
LN2=log(2.0)
def logdfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LN2-lgamma(mm//2+1)
def lse(vals):
    mx=max(vals); return mx+log(sum(exp(v-mx) for v in vals))
def Hf(x): return 0.0 if x<=0.0 or x>=1.0 else -x*log(x)-(1-x)*log(1-x)
def ab(d):
    a=d/(2.0*d-2); return a,1.0-a
def rinf(d):
    a,b=ab(d)
    return -(d*b*LN2 + d*a*log(d*a) - d*a + 0.5*d*log(0.5*d) - 0.5*d - a*log(a) + a - d*log(d) + d)
def psi(d,tau,w):
    a,b=ab(d)
    sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    if sig<=0 or rho<=0 or r<=0 or lam<=0 or w<=0 or w>=sig: return -1e18
    return (Hf(b)+b*Hf(tau/b)+(1-b)*Hf((b-tau)/(1-b))+2*sig*Hf(w/sig)+(w*log(w)-w)
            +rho*Hf(r/rho)+r*log(r)-r+0.5*lam*(log(lam)-1)-0.5*d*(log(d)-1))
def gh(f,x,y,h=1e-5):
    f0=f(x,y)
    fx=(f(x+h,y)-f(x-h,y))/(2*h); fy=(f(x,y+h)-f(x,y-h))/(2*h)
    fxx=(f(x+h,y)-2*f0+f(x-h,y))/h**2; fyy=(f(x,y+h)-2*f0+f(x,y-h))/h**2
    fxy=(f(x+h,y+h)-f(x+h,y-h)-f(x-h,y+h)+f(x-h,y-h))/(4*h*h)
    return f0,fx,fy,fxx,fyy,fxy
def globalmax(d,N=900):
    a,b=ab(d); best=None
    for i in range(1,N):
        tau=b*i/(N+1)
        sig=d*(b-tau)
        for k in range(1,40):
            w=sig*k/40.0
            v=psi(d,tau,w)
            if best is None or v>best[0]: best=(v,tau,w)
    x,y=best[1],best[2]
    for _ in range(100):
        _,fx,fy,fxx,fyy,fxy=gh(lambda u,v: psi(d,u,v),x,y)
        det=fxx*fyy-fxy*fxy
        if abs(det)<1e-20: break
        dx=(-fyy*fx+fxy*fy)/det; dy=(fxy*fx-fxx*fy)/det
        x+=dx; y+=dy
        if abs(dx)<1e-15 and abs(dy)<1e-15: break
    f0,fx,fy,fxx,fyy,fxy=gh(lambda u,v: psi(d,u,v),x,y)
    return x,y,f0,fxx,fyy,fxy
def exact_ratio(n,d):
    a,b=ab(d); k=int(round(a*n)); m=n-k
    if abs(a*n-k)>1e-9: return None
    logEX=(lgamma(n+1)-lgamma(m+1)-lgamma(k+1))+(lgamma(d*k+1)-lgamma(d*k-d*m+1)+logdfact(d*k-d*m))-logdfact(d*n)
    terms=[]
    for t in range(0,m+1):
        R=n-2*m+t
        if R<0: continue
        s1=d*(m-t); s2=d*t; s3=s1; s0=d*R
        jlo=max(0,(s1+s2+s3-s0+1)//2); jhi=min(s1,s3)
        vals=[]
        for j in range(jlo,jhi+1):
            Rj=s1+s2+s3-2*j
            if (s0-Rj)%2: continue
            vals.append(lgamma(s1+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s1-j+1)-lgamma(s3-j+1)+lgamma(s0+1)-lgamma(s0-Rj+1)+logdfact(s0-Rj))
        if not vals: continue
        lNt=(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
        terms.append(lNt+lse(vals)-logdfact(d*n))
    lm=max(terms); l2=lm+log(sum(exp(v-lm) for v in terms))
    return exp(l2-2*logEX)
print('=== off-diagonal saddles, K\'_d, and exact ratio comparison ===')
for d in [5,6]:
    tau,w,f0,fxx,fyy,fxy=globalmax(d)
    det=fxx*fyy-fxy*fxy
    a,b=ab(d); sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    phi=[b*(1-b),tau*(1-tau/b),(b-tau)*(1-2*b+tau)/(1-b),w*(1-w/sig)]
    lnC=(-0.5*sum(log(x) for x in phi)+0.5*log(sig/(sig-w))+0.5*log(rho/lam))
    cE=0.5*log(d/(4*pi*b*(1-b)))
    lnK=lnC+log(2*pi)-0.5*log(abs(det))-2*cE
    Hr=Hf(b)-rinf(d); gam=f0-2*Hr
    print('d=%d  saddle tau=%.6f w=%.6f Psi=%.9f  gamma_d=Psi-2(H-rinf)=%.9f  det=%.6f'%(d,tau,w,f0,gam,det))
    print('     lnC=%.6f cE=%.6f lnK\'=%.6f K\'=%.6f'%(lnC,cE,lnK,exp(lnK)))
    ns=[120,240,480] if d==5 else [60,120,240,480]
    for n in ns:
        rr=exact_ratio(n,d)
        if rr is None: continue
        print('     n=%4d ratio=%.6f  ratio/e^{gamma n}=%.6f  vs K\'=%.6f  (ln diff=%+.5f)'%(n,rr,rr/exp(gam*n),exp(lnK),log(rr)-gam*n-lnK))

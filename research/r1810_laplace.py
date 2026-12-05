# -*- coding: utf-8 -*-
"""R1659 (2): Laplace prefactor for E X^2.  c2 = ln A_d + ln(2 pi) - 0.5 ln det(-Hess Psi),  K_d=exp(c2-2cE)."""
import sys, json
from math import lgamma, log, exp, pi, sqrt
sys.stdout.reconfigure(encoding='utf-8')
LN2=log(2.0)
def log_dfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LN2-lgamma(mm//2+1)
def lse(vals):
    mx=max(vals); return mx+log(sum(exp(v-mx) for v in vals))
def alpha(d): return d/(2.0*d-2.0)
def ab(d):
    a=alpha(d); return a,1.0-a
def Hf(x): return 0.0 if x<=0.0 or x>=1.0 else -x*log(x)-(1-x)*log(1-x)
def rinf(d):
    a,b=ab(d)
    return -(d*b*LN2 + d*a*log(d*a) - d*a + 0.5*d*log(0.5*d) - 0.5*d - a*log(a) + a - d*log(d) + d)
def psi(d,tau,w):
    a,b=ab(d)
    sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    if sig<=0 or rho<=0 or r<=0 or lam<=0 or w<=0 or w>=sig: return -1e18
    return (Hf(b)+b*Hf(tau/b)+(1-b)*Hf((b-tau)/(1-b))+2*sig*Hf(w/sig)+(w*log(w)-w)
            +rho*Hf(r/rho)+r*log(r)-r+0.5*lam*(log(lam)-1)-0.5*d*(log(d)-1))
def grad_hess(f,x,y,h=1e-5):
    f0=f(x,y)
    fx=(f(x+h,y)-f(x-h,y))/(2*h); fy=(f(x,y+h)-f(x,y-h))/(2*h)
    fxx=(f(x+h,y)-2*f0+f(x-h,y))/h**2; fyy=(f(x,y+h)-2*f0+f(x,y-h))/h**2
    fxy=(f(x+h,y+h)-f(x+h,y-h)-f(x-h,y+h)+f(x-h,y-h))/(4*h*h)
    return f0,fx,fy,fxx,fyy,fxy
def saddle(d,x0,y0,iters=200):
    x,y=x0,y0
    for _ in range(iters):
        _,fx,fy,fxx,fyy,fxy=grad_hess(lambda u,v: psi(d,u,v),x,y)
        det=fxx*fyy-fxy*fxy
        if abs(det)<1e-18: break
        dx=(-fyy*fx+fxy*fy)/det; dy=(fxy*fx-fxx*fy)/det
        x+=dx; y+=dy
        if abs(dx)<1e-14 and abs(dy)<1e-14: break
    f0,fx,fy,fxx,fyy,fxy=grad_hess(lambda u,v: psi(d,u,v),x,y)
    det=-1.0  # placeholder
    H=[[fxx,fxy],[fxy,fyy]]
    detH=fxx*fyy-fxy*fxy
    return x,y,f0,fx,fy,H,detH
def logQ(n,d,m,t,jsum=None):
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
    if jsum is None:
        mx=max(vals); return mx+log(sum(exp(v-mx) for v in vals))-log_dfact(d*n)
    # return full per-j list (log of individual Q terms incl -log dfact(dn))
    return [(j,v-log_dfact(d*n)) for j,v in zip(js,vals)]
def terms_list(n,d):
    k=(d*n)//(2*d-2); m=n-k
    out=[]
    for t in range(0,m+1):
        if n-2*m+t<0: continue
        got=logQ(n,d,m,t,jsum='all')
        if got is None: continue
        lNt=(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
        for j,v in got: out.append((t,j,lNt+v))
    return out,m
print('=== saddle, Hessian, prefactor A_d ===')
res={}
for d in [3,4,5,6]:
    a,b=ab(d)
    x0,y0=b*b, 0.25
    x,y,f0,fx,fy,H,detH=saddle(d,x0,y0)
    # for d>=5 the diagonal is not the global max: also try other start
    x2,y2,f2,_,_,H2,detH2=saddle(d,0.8*b,0.05)
    print('d=%d  diag-saddle tau=%.10f w=%.10f  Psi=%.12f  (b^2=%.10f) |grad|=%.2e  Hess=%s det=%.6f  lam=%s'%(
        d,x,y,f0,b*b,sqrt(fx*fx+fy*fy),['%.4f'%v for v in (H[0][0],H[0][1],H[1][1])],detH,['%.4f'%v for v in (0.5*(H[0][0]+H[1][1])+sqrt(((H[0][0]-H[1][1])/2)**2+H[0][1]**2), 0.5*(H[0][0]+H[1][1])-sqrt(((H[0][0]-H[1][1])/2)**2+H[0][1]**2))]))
    print('      other start: tau=%.6f w=%.6f Psi=%.12f'%(x2,y2,f2))
    res[d]=dict(tau=x,w=y,psi=f0,H=H,det=detH,tau2=x2,w2=y2,psi2=f2)
print()
print('=== c2 and K_d from exact sums ===')
for d in [3,4]:
    a,b=ab(d)
    for n in ([200,400,800,1600] if d==3 else [300,600,1200,2400]):
        if abs(a*n-round(a*n))>1e-9: continue
        tl,m=terms_list(n,d)
        l1=None
        k=int(round(a*n))
        l1=(lgamma(n+1)-lgamma(m+1)-lgamma(k+1))+(lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m))-log_dfact(d*n)
        vals=[x[2] for x in tl]; mx=max(vals); l2=mx+log(sum(exp(v-mx) for v in vals))
        # saddle search among lattice
        tb,jb,vb=max(tl,key=lambda z:z[2])
        ta,wa=tb/n,jb/n
        f0=psi(d,ta,wa)
        A=exp(vb-n*f0+1.5*log(n))
        Hr=Hf(b)-rinf(d)
        cE=l1-n*Hr+0.5*log(n)
        c2=l2-n*f0+log(n)
        print('d=%d n=%4d  tau=%.5f w=%.5f  Psi=%.6f  A_d=%.6f  cE=%.6f c2=%.6f  K=%.6f'%(d,n,ta,wa,f0,A,cE,c2,exp(l2-2*l1)))
        res.setdefault(d,{}).setdefault('rows',[]).append(dict(n=n,tau=ta,w=wa,psi=f0,A=A,cE=cE,c2=c2,K=exp(l2-2*l1)))
json.dump(res,open('logs/r1810_laplace.json','w'),indent=1,default=float)
print('saved logs/r1810_laplace.json')
# -*- coding: utf-8 -*-
"""R1697: analytic profile of the carrier-length distribution: piece-by-piece decomposition."""
import sys, math
from math import log, exp, lgamma
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
d=4; n=1440; k=int(round(n*d/(2*d-2))); rho=d/(2.*d-2)
def lnC(a,b): return lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
def ln_dbld(x): return lgamma(x+1)-(x/2.0)*log(2.0)-lgamma(x/2.0+1)
zinf=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1))
L=ln_dbld((d-2)*k)-ln_dbld(d*n)
w=d*(d-1)
print('d=%d n=%d k=%d rho=%.4f zinf=%.6e'%(d,n,k,rho,zinf))
print(' l    lnEYl     lnC(n,l)  ln(l-1)!   lnC(n-l,k-l)  ln(k-l)!   l*lnw     lnSigma   SUM-const')
rows=[]
for l in (3,5,10,20,40,60,80,100,150,200,300,400):
    s=k-l; m=l*(d-2)
    t1=lnC(n,l); t2=lgamma(l)-0.0; t3=lnC(n-l,s); t4=lgamma(s+1); t5=l*log(w)
    lnE=ln_E(k,d,n,l)
    const=-log(2.0)+L
    lnSig=lnE-(t1+t2+t3+t4+t5-0.0)-const
    print('%4d %10.3f %10.3f %10.3f %12.3f %11.3f %9.3f %11.4f'%(l,lnE,t1,t2,t3,t4,t5,lnSig))
    rows.append((l,lnE,lnSig))
# model of lnSigma: m ln a0 + ln m - s ln zinf - 1.5 ln s
a0=(d-1.0)/(d-2)
print('\n l    lnSig      model=m*ln a0+ln m-s*ln zinf-1.5*ln s   diff')
for l,lnE,lnSig in rows:
    s=k-l; m=l*(d-2)
    mod=m*log(a0)+log(m)-s*log(zinf)-1.5*log(s)
    print('%4d %10.4f %14.4f %14.4f'%(l,lnSig,mod,lnSig-mod))

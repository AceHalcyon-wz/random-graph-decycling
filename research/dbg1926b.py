# -*- coding: utf-8 -*-
import math
from scipy.special import gammaln as LG
Hb=lambda x: 0.0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
def fphi(d,rho,sig,xi,N=200000.0):
    nu1=rho*(1-sig); nu2=sig*rho; nu3=nu1; nu4=1-rho*(2-sig)
    N1,N2,N3,N4=d*nu1*N,d*nu2*N,d*nu3*N,d*nu4*N
    e13=xi*N; e14=N1-e13; e34=N3-e13; e24=N2; e44=(N4-e14-e24-e34)/2.0
    if min(e13,e14,e34,e44)<-1e-9*N: return None
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(e13+1.0)-LG(e14+1.0)-LG(e24+1.0)-LG(e34+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    M=d*N
    tot=LG(M+1.0)-(M/2.0)*math.log(2.0)-LG(M/2.0+1.0)
    return (lc-tot)/N
d,rho=4,1/3.0
phi1=fphi(d,rho,1.0,0.0); print('phi1',phi1)
for sig,xi in [(1/3.0,4/9.0),(0.30,0.4),(0.36,0.48)]:
    f=fphi(d,rho,sig,xi)
    Hp=rho*Hb(sig)+(1-rho)*Hb(rho*(1-sig)/(1-rho))
    G=f+Hp
    print('sig=%.4f xi=%.4f fphi=%.6f Hp=%.6f G=%.6f rate=%.6f'%(sig,xi,f,Hp,G,G-Hb(rho)-2*phi1))

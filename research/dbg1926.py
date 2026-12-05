# -*- coding: utf-8 -*-
import math
from scipy.special import gammaln as LG
def machine_p(d,n,m,s,x):
    N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
    e44=(N4-N1-N2-N3+2*x)/2.0
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(x+1.0)-LG(N1-x+1.0)-LG(N2+1.0)-LG(N3-x+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    M=d*n
    tot=LG(M+1.0)-(M/2.0)*math.log(2.0)-LG(M/2.0+1.0)
    return lc-tot, (N1,N2,N3,N4,x,e44)
def fphi(d,rho,sig,xi,N):
    nu1=rho*(1-sig); nu2=sig*rho; nu3=nu1; nu4=1-rho*(2-sig)
    N1,N2,N3,N4=d*nu1*N,d*nu2*N,d*nu3*N,d*nu4*N
    e13=xi*N; e14=N1-e13; e34=N3-e13; e24=N2; e44=(N4-e14-e24-e34)/2.0
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(e13+1.0)-LG(e14+1.0)-LG(e24+1.0)-LG(e34+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    M=d*N
    tot=LG(M+1.0)-(M/2.0)*math.log(2.0)-LG(M/2.0+1.0)
    return (lc-tot)/N, (N1,N2,N3,N4,e13,e14,e24,e34,e44)
d,rho,sig,xi=4,1/3.0,1/3.0,4/9.0
for n in (300,3000,30000):
    m=int(round(rho*n)); s=int(round(sig*m)); x=int(round(xi*n))
    p,parts=machine_p(d,n,m,s,x)
    q,qp=fphi(d,rho,s/m,x/n,float(n))
    print('n=%6d m=%5d s=%4d x=%5d  machine p=%.6f  fphi=%.6f  parts=%s'%(n,m,s,x,p,q,tuple(round(v,2) for v in parts)))
    print('        fphi parts',tuple(round(v,2) for v in qp))
for N in (100,1000,10000,100000,1000000):
    q,qp=fphi(d,rho,sig,xi,float(N))
    print('N=%8d phi=%.8f parts=%s'%(N,q,tuple(round(v,1) for v in qp)))

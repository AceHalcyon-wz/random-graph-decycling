# -*- coding: utf-8 -*-
import sys
from mpmath import mp, mpf, log, exp, sqrt, binomial, loggamma, pi, diff, gamma
mp.dps=80
sys.stdout.reconfigure(encoding='utf-8')
def series_F(d,K):
    b=[mpf(0)]*(K+1); q=mpf(d)/2**d
    for k in range(1,K+1): b[k]=binomial(k*(d-1),k-1)*q**k/k
    A=[mpf(0)]*(K+1); C=[mpf(0)]*(K+1); A[0]=C[0]=mpf(1)
    for k in range(1,K+1): A[k]=b[k]; C[k]=b[k]*(2-d)
    H=[mpf(0)]*(K+1); H[0]=A[0]/C[0]
    for n in range(1,K+1):
        H[n]=(A[n]-sum(C[i]*H[n-i] for i in range(1,n+1)))/C[0]
    F=[mpf(0)]*(K+1); F[0]=mp.sqrt(H[0])
    for n in range(1,K+1):
        F[n]=(H[n]-sum(F[i]*F[n-i] for i in range(1,n)))/(2*F[0])
    return F
for d in [3,4,5]:
    K=900; F=series_F(d,K)
    Bs=mpf(1)/(d-2); xstar=2**d*(d-2)**(d-2)/(d*(d-1)**(d-1))
    Gp=lambda u: mpf(d)/2**d*(1+u)**(d-1)
    xf=lambda u: u/Gp(u)
    xpp=diff(xf,Bs,2)
    a0=sqrt((1+Bs)/(d-2))*(abs(xpp)/2)**(mpf(1)/4)
    print('d=%d x*=%.10f a0=%.10f'%(d,float(xstar),float(a0)))
    for k in [50,100,200,400,600,800]:
        if k>K: continue
        pred=a0*xstar**(-k)*mpf(k)**(mpf(-3)/4)/gamma(mpf(1)/4)
        ratio=F[k]/pred
        # also try exponent -1/2
        pred2=a0*xstar**(-k)*mpf(k)**(mpf(-1)/2)/gamma(mpf(1)/4)
        print('  k=%3d  F_k=%.6e  ratio(exp-3/4)=%.8f   ratio(exp-1/2)=%.6f'%(k,float(F[k]),float(ratio),float(F[k]/pred2)))

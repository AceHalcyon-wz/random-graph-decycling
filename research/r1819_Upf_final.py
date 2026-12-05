# -*- coding: utf-8 -*-
"""R1660 final numbers: U_n = C_u n^{1/4} e^{-a_d n}, analytic vs fitted (with x*^{-1/4})."""
import sys
from fractions import Fraction
from mpmath import mp, mpf, log, exp, sqrt, binomial, loggamma, pi, diff, gamma, nstr
mp.dps=50
sys.stdout.reconfigure(encoding='utf-8')
def series_F(d,K):
    b=[mpf(0)]*(K+1); q=mpf(d)/2**d
    for k in range(1,K+1): b[k]=binomial(k*(d-1),k-1)*q**k/k
    A=[mpf(0)]*(K+1); C=[mpf(0)]*(K+1); A[0]=C[0]=mpf(1)
    for k in range(1,K+1): A[k]=b[k]; C[k]=b[k]*(2-d)
    H=[mpf(0)]*(K+1); H[0]=A[0]/C[0]
    for n in range(1,K+1): H[n]=(A[n]-sum(C[i]*H[n-i] for i in range(1,n+1)))/C[0]
    F=[mpf(0)]*(K+1); F[0]=mp.sqrt(H[0])
    for n in range(1,K+1): F[n]=(H[n]-sum(F[i]*F[n-i] for i in range(1,n)))/(2*F[0])
    return F
def logU(n,d,F):
    al=mpf(d)/(2*d-2)
    if abs(al*n-round(al*n))>1e-12: return None
    k=int(round(al*n))
    c=log(abs(F[k]))+loggamma(k+1); dk=d*k
    logC=loggamma(dk+1)-loggamma(2*k+1)-loggamma(dk-2*k+1)
    logdf2=loggamma(2*k+1)-k*log(2)-loggamma(k+1)
    return d*k*log(2)+c-logC-logdf2
def a_rate(d):
    al=mpf(d)/(2*d-2); rho=mpf(1)/4*(mpf(d)/(d-1))**(d-1)
    return al*log(2*rho)
def analytic(d):
    Bs=mpf(1)/(d-2); xstar=2**d*(d-2)**(d-2)/(d*(d-1)**(d-1))
    Gp=lambda u: mpf(d)/2**d*(1+u)**(d-1)
    xf=lambda u: u/Gp(u)
    xpp=diff(xf,Bs,2)
    a0=sqrt((1+Bs)/(d-2))*(abs(xpp)/2)**(mpf(1)/4)
    al=mpf(d)/(2*d-2)
    logCu=(log(al)/4 + log(a0) - log(xstar)/4 - loggamma(mpf(1)/4) + log(2*pi)
           + log(2*mpf(d-2)/d)/2 - log(2)/2)
    return logCu, a0, xstar, xpp
out={}
for d in [3,4,5,6]:
    fr=Fraction(d,2*d-2); den=fr.denominator
    K=1900; F=series_F(d,K); ar=a_rate(d)
    rows=[]; n=den*10; nmax=int(K*mpf(2*d-2)/d)
    while n<=nmax:
        lu=logU(n,d,F)
        if lu is not None: rows.append((n,lu+ar*n-mpf(1)/4*log(n)))
        n+=max(den,((nmax//26)//den)*den)
    X=[mpf(1)/sqrt(r[0]) for r in rows[-6:]]; Y=[r[1] for r in rows[-6:]]
    N=len(X); Sx=sum(X); Sy=sum(Y); Sxx=sum(x*x for x in X); Sxy=sum(x*y for x,y in zip(X,Y))
    c1=(N*Sxy-Sx*Sy)/(N*Sxx-Sx*Sx); c=(Sy-c1*Sx)/N
    la,a0,xs,xpp=analytic(d)
    print('d=%d  x*=%.8f a0=%.9f | analytic logC_u=%.9f C_u=%.9f | fitted logC_u=%.9f C_u=%.9f  diff=%.2e  n_max=%d'%(
        d,float(xs),float(a0),float(la),float(exp(la)),float(c),float(exp(c)),float(c-la),rows[-1][0]))
    out[d]=dict(xstar=str(xs),a0=str(a0),logCu=str(la),Cu=str(exp(la)),fit_logCu=str(c),fit_Cu=str(exp(c)),c1=str(c1),nmax=rows[-1][0])
import json, io
json.dump(out,open('logs/r1819_Upf.json','w'),indent=1)
print('saved logs/r1819_Upf.json')

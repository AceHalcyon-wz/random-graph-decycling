# -*- coding: utf-8 -*-
"""R1660: exact prefactor of U_n (pf conditional probability) via singularity analysis of F=sqrt((1+B)/(1+(2-d)B))."""
import sys
from mpmath import mp, mpf, log, exp, sqrt, binomial, nstr, pi
mp.dps=60
sys.stdout.reconfigure(encoding='utf-8')
def series_F(d,K):
    """power series coeffs of B(x) (Lagrange) and F=sqrt((1+B)/(1+(2-d)B)), truncated at x^K"""
    # b_k = (1/k)*(d/2^d)^k*C(k(d-1),k-1)
    b=[mpf(0)]*(K+1)
    q=mpf(d)/2**d
    for k in range(1,K+1):
        b[k]=binomial(k*(d-1),k-1)*q**k/k
    # 1+B and 1+(2-d)B as series
    A=[mpf(0)]*(K+1); C=[mpf(0)]*(K+1)
    A[0]=mpf(1); C[0]=mpf(1)
    for k in range(1,K+1):
        A[k]=b[k]; C[k]=b[k]*(2-d)
    # F = sqrt(A/C): compute H=A/C then sqrt by Newton
    H=[mpf(0)]*(K+1); H[0]=A[0]/C[0]
    for n in range(1,K+1):
        s=A[n]-sum(C[i]*H[n-i] for i in range(1,n+1))
        H[n]=s/C[0]
    F=[mpf(0)]*(K+1); F[0]=mp.sqrt(H[0])
    for n in range(1,K+1):
        s=H[n]-sum(F[i]*F[n-i] for i in range(1,n))
        F[n]=s/(2*F[0])
    return b,F
def a_rate(d):
    al=mpf(d)/(2*d-2); b=1-al
    rho=mpf(1)/4*(mpf(d)/(d-1))**(d-1)
    return al*log(2*rho)
def logU(n,d,F,K):
    """U_n = 2^{dk} c_k/[C(dk,2k)(2k-1)!!], c_k=k! F_k ; k=al n"""
    al=mpf(d)/(2*d-2); k=int(round(al*n))
    if abs(al*n-k)>1e-9: return None,k
    c=log(abs(F[k]))+mp.loggamma(k+1)   # log(k! F_k)
    # log denominator: log C(dk,2k) + log (2k-1)!!
    dk=d*k
    logC=mp.loggamma(dk+1)-mp.loggamma(2*k+1)-mp.loggamma(dk-2*k+1)
    logdf2=mp.loggamma(2*k+1)-k*log(2)-mp.loggamma(k+1)   # log (2k-1)!!
    return d*k*log(2)+c-logC-logdf2, k
for d in [3,4,5]:
    K=700
    b,F=series_F(d,K)
    ar=a_rate(d)
    print('=== d=%d  a_d=%.12f ==='%(d,ar))
    rows=[]
    for n in [60,90,120,180,240,360,480,600,720,900,1050]:
        if abs(mpf(d)/(2*d-2)*n-round(mpf(d)/(2*d-2)*n))>1e-9: continue
        lu,k=logU(n,d,F,K)
        if lu is None: continue
        rate=lu/n
        resid=lu+ar*n   # should be beta*ln n + const
        rows.append((n,rate,resid))
        print('  n=%4d  logU/n=%.10f  (logU + a_d n)=%+.6f   /ln n=%.6f'%(n,rate,resid,resid/log(n)))
    # fit resid = beta ln n + c on last points
    import itertools
    xs=[log(r[0]) for r in rows]; ys=[r[2] for r in rows]
    m=len(xs)
    if m>=3:
        # least squares on last 5
        X=xs[-5:]; Y=ys[-5:]
        Sx=sum(X); Sy=sum(Y); Sxx=sum(x*x for x in X); Sxy=sum(x*y for x,y in zip(X,Y))
        N=len(X); beta=(N*Sxy-Sx*Sy)/(N*Sxx-Sx*Sx); c=(Sy-beta*Sx)/N
        print('  fit: beta=%.6f  c=%.6f  (C_U=%.6f)'%(beta,c,exp(c)))
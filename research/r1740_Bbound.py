
import sys,math
from math import comb,factorial,log,exp,lgamma
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
def dfact(m):
    assert m%2==1 and m>=1
    return factorial(m)//(2**((m-1)//2)*factorial((m-1)//2))
def q3(n,d,m,t):
    N=d*n; s0=d*(n-2*m+t); s1=d*(m-t); s2=d*t; s3=s1
    tot=0
    for j in range(0,min(s1,s3)+1):
        R=s1+s2+s3-2*j
        if R>s0: continue
        ways=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
        inj=factorial(s0)//factorial(s0-R); rem=s0-R
        tot+=ways*inj*(dfact(rem-1) if rem>0 else 1)
    return Fraction(tot,dfact(N-1))
def p_closed(n,d,m):
    N=d*n; s=d*m; k=n-m
    return Fraction(2**s*factorial(d*k)*factorial(N//2),(factorial(k)*factorial(N)))
def logZ(N,s):
    lp=lgamma(N-s+1)-lgamma(N-2*s+1); q=(N-2*s)//2
    ldf=q*math.log(2)+lgamma(q+0.5)-0.5*math.log(math.pi) if q>0 else 0.0
    return lp+ldf
def lam_cond_exact(d,n):
    k=d*n//(2*d-2); m=n-k; N=d*n; s=d*m; C2=comb(d,2); A=2*C2*C2; Zt=logZ(N,s)
    return (k*C2*exp(logZ(N-2,s)-Zt), comb(k,2)*A*exp(logZ(N-4,s)-Zt), k*m*A*exp(logZ(N-4,s-2)-Zt))
def lam_cm_exact(d,n):
    N=d*n; C2=comb(d,2); A=2*C2*C2
    return n*C2/(N-1)+comb(n,2)*A/((N-1)*(N-3))
d=4
print('  n  ratio_CM   p_CM      R_n      p_simple   K_bound=ratio_CM/(p_simple Rn^2)')
rows=[]
for n in (12,15,18,21,24,27,30,33):
    k=d*n//(2*d-2); m=n-k; C=comb(n,m); p=p_closed(n,d,m)
    Wt=[]
    for t in range(max(0,2*m-n),m+1):
        nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        if nt: Wt.append(float(nt*q3(n,d,m,t)))
    EX=float(C*p); ratioCM=sum(Wt)/EX**2
    Rn=exp(lam_cm_exact(d,n)-sum(lam_cond_exact(d,n)))
    psimple=Rn*float(p)
    Kb=ratioCM/(psimple*Rn*Rn)
    rows.append((n,ratioCM,float(p),Rn,psimple,Kb))
    print('%3d  %8.5f  %9.6f  %.5f   %9.6f   %8.2f'%(n,ratioCM,float(p),Rn,psimple,Kb))


import sys,math
from math import comb,factorial,log,exp,lgamma
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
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
        inj=factorial(s0)//factorial(s0-R)
        rem=s0-R; tail=dfact(rem-1) if rem>0 else 1
        tot+=ways*inj*tail
    return Fraction(tot,dfact(N-1))
def p_closed(n,d,m):
    N=d*n; s=d*m; k=n-m
    return Fraction(2**s*factorial(d*k)*factorial(N//2),(factorial(k)*factorial(N)))
# ---- pair simplicity S(u) ----
def sinkhorn_pair(d,u):
    al=d/(2*d-2); b=1-al
    f=np.array([1-2*b+u, b-u, u, b-u])
    allowed=[(0,0),(0,1),(0,2),(0,3),(1,3)]
    p={}
    for (i,j) in allowed: p[(i,j)]=(2*f[i]*f[j]) if i!=j else f[i]**2
    a=np.ones(4)
    for it in range(200000):
        S=np.zeros(4)
        for (i,j) in allowed:
            q=p[(i,j)]*a[i]*a[j]
            if i==j: S[i]+=2*q
            else: S[i]+=q; S[j]+=q
        a=a*np.sqrt(2*f/np.maximum(S,1e-300)); a=np.clip(a,1e-14,1e14)
        if np.max(np.abs(S-2*f))<1e-16: break
    q={(i,j):p[(i,j)]*a[i]*a[j] for (i,j) in allowed}
    return f,q
def lam_cond(d,u):
    f,q=sinkhorn_pair(d,u); C2=comb(d,2)
    self0=C2*q[(0,0)]/(d*f[0])
    d00=C2*C2*q[(0,0)]**2/(d*d*f[0]**2) if f[0]>1e-14 else 0.0
    def d0i(i):
        if f[i]<=1e-14: return 0.0
        return 2*C2*C2*f[0]*f[i]*(q[(0,i)]/(2*d*f[0]*f[i]))**2
    d01=d0i(1); d02=d0i(2); d03=d0i(3)
    d13=2*C2*C2*f[1]*f[3]*(q[(1,3)]/(2*d*f[1]*f[3]))**2
    return self0+d00+d01+d02+d03+d13
d=4
lamCM=(d*d-1)/4
def Sfun(u):
    if u>=0.9999*(d/(2*d-2)): u=0.9999*(d/(2*d-2))
    if u<1e-6: u=1e-6
    return exp(lamCM-lam_cond(d,u))
# ---- R_n predicted (exact Z-ratio form) ----
from math import lgamma
def logZ(N,s):
    lp=lgamma(N-s+1)-lgamma(N-2*s+1); q=(N-2*s)//2
    ldf=q*math.log(2)+lgamma(q+0.5)-0.5*math.log(math.pi) if q>0 else 0.0
    return lp+ldf
def lam_cond_exact(dd,n):
    k=dd*n//(2*dd-2); m=n-k; N=dd*n; s=dd*m; C2=comb(dd,2); A=2*C2*C2; Zt=logZ(N,s)
    return (k*C2*exp(logZ(N-2,s)-Zt), comb(k,2)*A*exp(logZ(N-4,s)-Zt), k*m*A*exp(logZ(N-4,s-2)-Zt))
def lam_cm_exact(dd,n):
    N=dd*n; C2=comb(dd,2); A=2*C2*C2
    return n*C2/(N-1), comb(n,2)*A/((N-1)*(N-3))
print(' u     S(u)')
for u in [0.05,1/9,0.15,0.2,0.25]:
    print(' %.4f  %.6f'%(u,Sfun(u)))
print()
print(' n   ratio_CM(exact)  pred_simple = ratio_CM*<rho*S>/<rho>/R_n^2   MC_simple')
MC={12:1.0747,15:1.0772,18:1.1018,21:1.1051}
for n in (12,15,18,21):
    k=d*n//(2*d-2); m=n-k
    p=p_closed(n,d,m); C=comb(n,m)
    EX=C*p
    W=[]; 
    for t in range(max(0,2*m-n),m+1):
        nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        if not nt: continue
        Qt=q3(n,d,m,t); W.append((t,float(nt*Qt)))
    tot=sum(w for _,w in W); ratioCM=tot/float(EX**2)
    num=sum(w*Sfun(t/n) for t,w in W)
    lc=sum(lam_cm_exact(d,n)); l1,l2,l3=lam_cond_exact(d,n); Rn=exp(lc-l1-l2-l3)
    pred=ratioCM*(num/tot)/(Rn*Rn)
    print(' %2d   %.6f          %.6f    (R_n=%.5f)   %.4f'%(n,ratioCM,pred,Rn,MC[n]))

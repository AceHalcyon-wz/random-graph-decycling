# r1875_diag.py : localize discrepancy between implicit-iteration series (r1845_pred) and Lagrange closed form
import math, json
d=4; K=10; N=K+2
Gp=[0.0]*(N+1); Gpp=[0.0]*(N+1)
for j in range(d): Gp[j]=(j+1)*math.comb(d,j+1)/2**d
for j in range(d-1): Gpp[j]=(j+2)*(j+1)*math.comb(d,j+2)/2**d
def mul(a,b):
    c=[0.0]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j in range(N+1-i):
                if b[j]: c[i+j]+=x*b[j]
    return c
def comp(coef,B):
    out=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
    for cf in coef:
        if cf:
            for i in range(N+1): out[i]+=cf*p[i]
        p=mul(p,B)
    return out
B=[0.0]*(N+1)
for _ in range(20000):
    ph=comp(Gp,B); new=[0.0]*(N+1)
    for i in range(N): new[i+1]=ph[i]
    dif=max(abs(new[i]-B[i]) for i in range(N+1)); B=new
    if dif<1e-24: break
print("B iter:", [round(B[k],10) for k in range(1,K+1)])
Bcf=[0.0]*(N+1)
c=d/2**d
for k in range(1,K+1): Bcf[k]=c**k*math.comb(k*(d-1),k-1)/k
print("B closed:",[round(Bcf[k],10) for k in range(1,K+1)])
print("diff:",[f"{B[k]-Bcf[k]:.2e}" for k in range(1,K+1)])
phb=comp(Gpp,B); phi=[0.0]*(N+1)
for i in range(N): phi[i+1]=phb[i]
print("phi:",[round(phi[k],10) for k in range(1,K+1)])
# check phi = (d-1)B/(1+B)
inv=[(-1.0)**n for n in range(N+1)]
invB=mul(inv,B)
phi2=[(d-1)*invB[k] for k in range(N+1)]
print("phi via B:",[round(phi2[k],10) for k in range(1,K+1)])
print("phi diff:",[f"{phi[k]-phi2[k]:.2e}" for k in range(1,K+1)])
# F by exp formula
Ut=[0.0]*(N+1); cur=[0.0]*(N+1); cur[0]=1.0
for n in range(1,N+1):
    cur=mul(cur,phi)
    for i in range(N+1): Ut[i]+=cur[i]/(2*n)
F=[0.0]*(N+1); F[0]=1.0
for n in range(1,N+1): F[n]=sum(i*Ut[i]*F[n-i] for i in range(1,n+1))/n
print("F exp:",[round(F[k],8) for k in range(1,K+1)])
# F via closed-form composition with H(B)
from fractions import Fraction as Fr
def binom_series(alpha, K):
    out=[Fr(1)]
    for n in range(1,K+1): out.append(out[-1]*Fr(alpha-(n-1), n))
    return out
# use floats with binomial general
def gbinom(alpha,n):
    r=1.0
    for i in range(n): r*=(alpha-i)/(i+1)
    return r
Ht=[sum(gbinom(0.5,i)*gbinom(-0.5,n-i)*(d-2)**(n-i) for i in range(n+1)) for n in range(K+1)]
print("Ht:",Ht)
powB=[[0.0]*(N+1) for _ in range(K+1)]; powB[0][0]=1.0
for p in range(1,K+1): powB[p]=mul(powB[p-1],B)
Fc=[sum(Ht[p]*powB[p][n] for p in range(K+1)) for n in range(N+1)]
print("F comp:",[round(Fc[k],8) for k in range(1,K+1)])
print("F diff:",[f"{F[k]-Fc[k]:.2e}" for k in range(1,K+1)])
# ratio checks: EL = 0.5*[x^k](F phi)/[x^k]F
Fphi=mul(F,phi)[:N+1]
FphiC=mul(Fc,phi)[:N+1]
for k in (6,8,10):
    print(k,"EL exp=",0.5*sum(phi[i]*F[k-i] for i in range(k+1))/F[k],"EL comp=",0.5*FphiC[k]/Fc[k])

# -*- coding: utf-8 -*-
import math
from mpmath import mp, mpf, log, loggamma
mp.dps=60
d,n=4,12
k=n*d//(2*d-2); K=k
tau=[mpf(0)]+[mpf(d**m)/mpf(m)*mpf(math.comb(m*(d-1),m-1)) for m in range(1,K+1)]
one=[mpf(1)]+tau[1:]
def mul(A,B,K):
    C=[mpf(0)]*(K+1)
    for i,a in enumerate(A):
        if a==0: continue
        for j in range(min(len(B),K+1-i)):
            if B[j]!=0: C[i+j]+=a*B[j]
    return C
p=[mpf(1)]+[mpf(0)]*K
for _ in range(d-2): p=mul(p,one,K)
s=[mpf(0)]*(K+1)
for m in range(1,K+1): s[m]=mpf(d*(d-1))*p[m-1]
print('s1..4',[float(x) for x in s[1:5]])
D=[mpf(0)]*(K+1); D[0]=mpf(1)
for m in range(1,K+1): D[m]=sum(s[i]*D[m-i] for i in range(1,m+1))
print('D1,D2',float(D[1]),float(D[2]))
sp=[mpf(m)*s[m] for m in range(1,K+1)]+[mpf(0)]
spD=mul(sp,D,K)
L=[mpf(0)]*(K+1)
for m in range(1,K+1): L[m]=-spD[m-1]/mpf(m)
print('L1,L2',float(L[1]),float(L[2]))
W=[-L[m]/2 for m in range(K+1)]
print('W1,W2',float(W[1]),float(W[2]))
B=[mpf(0)]*(K+1); B[0]=mpf(1)
for m in range(1,K+1):
    B[m]=sum(mpf(i)*W[i]*B[m-i] for i in range(1,m+1))/mpf(m)
print('B coefs',[float(x) for x in B[1:K+1]])
ln_ratio=loggamma((d-2)*k+1)-(loggamma(d*n+1)-(mpf(d*n)/2)*log(2)-loggamma(mpf(d*n)/2+1))
print('ln ratio',float(ln_ratio),'ln k!',float(loggamma(k+1)),'ln Bk',float(log(B[k])))
print('lnEX',float(ln_ratio+loggamma(k+1)+log(B[k])))

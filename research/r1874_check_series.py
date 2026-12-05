# check_series.py: direct formal power series for F=(1-phi)^{-1/2} vs Lagrange closed form
from fractions import Fraction as F
import json

def direct(d, K):
    c = F(d, 2**d)
    # B coefficients: b_k = (c^k/k) C(k(d-1), k-1)
    from math import comb
    B = [F(0)]*(K+1)
    for k in range(1, K+1):
        B[k] = F(c**k * comb(k*(d-1), k-1), k)
    # compose H(B) where H(t) = ((1+t)/(1-(d-2)t))^{1/2} as series in t to order K
    # compute H coefficients via binomial series: (1+t)^{1/2} * (1-(d-2)t)^{-1/2}
    import math
    def binom_series(alpha, K):
        out=[F(1)]
        for n in range(1,K+1):
            out.append(out[-1]*F(alpha-(n-1), n))
        return out
    h1 = binom_series(F(1,2), K)          # (1+t)^{1/2}
    # (1-(d-2)t)^{-1/2}
    h2=[F(1)]
    for n in range(1,K+1):
        h2.append(h2[-1]*F(F(1,2)+(n-1), n)*F(d-2))
    Ht=[sum(h1[i]*h2[n-i] for i in range(n+1)) for n in range(K+1)]
    # powers of B
    powB=[[F(0)]*(K+1) for _ in range(K+1)]
    powB[0][0]=F(1)
    for p in range(1,K+1):
        prev=powB[p-1]
        for n in range(1,K+1):
            s=F(0)
            for m in range(1,n+1):
                if prev[n-m]!=0 and B[m]!=0:
                    s+=prev[n-m]*B[m]
            powB[p][n]=s
    Fx=[sum(Ht[p]*powB[p][n] for p in range(K+1)) for n in range(K+1)]
    # phi(B)= (d-1)B/(1+B)
    inv1B=[F((-1)**n) for n in range(K+1)]
    phiB=[sum(inv1B[i]*B[n-i] for i in range(n+1))*F(d-1) for n in range(K+1)]
    # (F*phi)
    Fphi=[sum(Fx[i]*phiB[n-i] for i in range(n+1)) for n in range(K+1)]
    return Fx, Fphi

d=4; K=10
Fx,Fphi=direct(d,K)
from math import comb
for k in range(4, K+1):
    print(k, "F_k=",float(Fx[k]), " Fphi_k=",float(Fphi[k]), " ratio/2=", float(Fphi[k]/Fx[k]/2))

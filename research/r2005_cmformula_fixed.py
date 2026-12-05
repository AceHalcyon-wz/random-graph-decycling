# -*- coding: utf-8 -*-
"""R1686: exact CM formula for carriers E Y_l (simple cycles l>=3), loops (l=1) and doubles (l=2).
Phi_l(t) = w_l * (1+t)^{d-2} for l=1 (w=C(d,2)), l=2 (w=(d)_2^2/2), l>=3 (w=(d)_2).
Z = (#vertex sets) * s! * [z^s] Phi(t) with tau = d z (1+tau)^{d-1};
[z^s] t^a = (a/s) d^s C((d-1)s, s-a)  (Lagrange, a>=1); a=0 -> only s=0.
E X = ((d-2)k)!/(dn-1)!! * Z.
"""
import math
from math import comb, lgamma, log, factorial
def lfact(x): return lgamma(x+1.0)
def logcomb(n,k):
    if k<0 or k>n: return -1e18
    return lfact(n)-lfact(k)-lfact(n-k)
def log_dbld(m): return lfact(m)-(m//2)*log(2.0)-lfact(m//2)
def phi_coefs(d,L):
    # Phi_l(t)=w_l(1+t)^{d-2}; for l=2 the weight (d)_2^2/2 enters once, so w=(d)_2/sqrt2.
    if L==1: w=float(comb(d,2))
    elif L==2: w=d*(d-1)/math.sqrt(2.0)
    else: w=float(d*(d-1))
    return [w*comb(d-2,a) for a in range(d-1)]
def poly_pow(cs,L):
    p=[1]
    for _ in range(L):
        q=[0]*(len(p)+len(cs)-1)
        for i,a in enumerate(p):
            for j,b in enumerate(cs):
                q[i+j]+=a*b
        p=q
    return p
def log_coef_z(cs,L,s,d):
    """[z^s] (sum cs[a] t^a) composed with tau=dz(1+tau)^{d-1}"""
    p=poly_pow(cs,L)
    if s==0: return log(p[0]) if p[0]>0 else -1e18
    terms=[]
    for a,c in enumerate(p):
        if c<=0 or a==0: continue
        if s-a<0 or s-a>(d-1)*s: continue
        terms.append(log(c)+log(a)-log(s)+s*log(d)+lfact((d-1)*s)-lfact(s-a)-lfact((d-1)*s-s+a))
    if not terms: return -1e18
    mx=max(terms); return mx+log(sum(math.exp(t-mx) for t in terms))
def EX_l(d,n,L):
    k=n*d//(2*d-2); s=k-L
    if s<0: return 0.0
    cs=phi_coefs(d,L)
    lz=log_coef_z(cs,L,s,d)
    # vertex-set count: loops l=1: n choices; doubles l=2: C(n,2); l>=3: C(n,L)(L-1)!/2
    if L==1: lsets=log(n)
    elif L==2: lsets=log(comb(n,2))
    else: lsets=log(comb(n,L))+lfact(L-1)-log(2.0)
    return math.exp(lsets+logcomb(n-L,s)+lfact((d-2)*k)-log_dbld(d*n)+lz+lfact(s))
if __name__=='__main__':
    for d in (3,4):
        for n in ([12,16,20,24] if d==3 else [12,15,18,21,24]):
            k=n*d//(2*d-2)
            vals=[EX_l(d,n,L) for L in range(1,k+1)]
            print('d=%d n=%2d k=%2d  E1=%.4f E2=%.4f  sum_l>=3=%.4f  tot=%.4f'%(d,n,k,vals[0],vals[1],sum(vals[2:]),sum(vals)))
            print('    per-l: '+' '.join('L%d:%.4f'%(L+1,v) for L,v in enumerate(vals)))

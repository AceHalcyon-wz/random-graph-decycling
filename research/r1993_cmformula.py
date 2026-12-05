# -*- coding: utf-8 -*-
import json, math
from math import comb, lgamma, log, factorial
from fractions import Fraction

def lfact(x): return lgamma(x+1.0)
def logcomb(n,k):
    if k<0 or k>n: return -1e18
    return lfact(n)-lfact(k)-lfact(n-k)
def log_dbldfact_odd(m):
    return lfact(m) - (m//2)*log(2.0) - lfact(m//2)

def coefs_phi(d):
    cs=[]
    for a in range(0, d-1):
        f=Fraction(factorial(d), factorial(d-2-a))
        g=Fraction(factorial(d-2), factorial(d-2-a))
        cs.append(f*g/Fraction(factorial(a)))
    return cs

def poly_pow(cs,L):
    p=[Fraction(1)]
    for _ in range(L):
        q=[Fraction(0)]*(len(p)+len(cs)-1)
        for i,a in enumerate(p):
            if a==0: continue
            for j,b in enumerate(cs):
                if b: q[i+j]+=a*b
        p=q
    return p

def log_ZT(d,k,L):
    s=k-L
    p=poly_pow(coefs_phi(d),L)
    if s==0: return math.log(float(p[0]))
    terms=[]
    for nn,c in enumerate(p):
        if c==0: continue
        if nn<1 or nn>s: continue
        lc=log(float(c)); ll=log(nn)-log(s)+s*log(d)+logcomb((d-1)*s, s-nn)
        terms.append(lc+ll+lfact(s))
    if not terms: return -1e18
    mx=max(terms); return mx+log(sum(math.exp(t-mx) for t in terms))

def EX_T(d,k,L):
    return math.exp(lfact((d-2)*k)-log_dbldfact_odd(d*n if False else d*n) + log_ZT(d,k,L)) if False else None

def EX_T2(d,n,k,L):
    s=k-L
    if s<0: return 0.0
    return math.exp(lfact((d-2)*k)-log_dbldfact_odd(d*n)+log_ZT(d,k,L)+logcomb(n-L,k-L)) if s>=0 else 0.0

def EY(d,n,L):
    k=n*d//(2*d-2)
    return comb(n,L)*factorial(L-1)//2*EX_T2(d,n,k,L), k

pts=json.load(open('logs/r1937_cm.json',encoding='utf-8'))
print('=== exact CM formula vs measured EX_pf (r1937_cm.json) ===')
for p in pts:
    n,d,k=p['n'],p['d'],p['k']
    tot=0.0; per=[]
    for L in range(3,k+1):
        ey=comb(n,L)*factorial(L-1)//2*EX_T2(d,n,k,L)
        tot+=ey; per.append((L,ey))
    print('n=%2d d=%d k=%2d  formula EX_pf=%.4f  meas EX=%.4f (G=%d)'%(n,d,k,tot,p['EX'],p['G']))
    print('    per-L: '+' '.join('L%d:%.3f'%(L,v) for L,v in per))

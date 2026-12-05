# r1901: NUMERIC Puiseux analysis: 1/k correction of the u-law (A2 coefficients), with truncation
import mpmath as mp, json, time
from fractions import Fraction as Fr
from math import comb
mp.mp.dps=40

DEG=1
UP=[10**9]

def pzero(): return [mp.mpf(0)]*DEG
def padd(a,b,s=1): return [a[i]+s*b[i] for i in range(DEG)]
def pmul(a,b):
    out=[mp.mpf(0)]*DEG
    for i,x in enumerate(a):
        if x==0: continue
        for j,y in enumerate(b):
            if i+j<DEG: out[i+j]+=x*y
    return out
def pconst(c):
    o=[mp.mpf(0)]*DEG; o[0]=mp.mpf(c); return o
def pisconst(a): return all(a[i]==0 for i in range(1,DEG))
def pnz(a): return any(x!=0 for x in a)

def scl(a):
    return {e:v for e,v in a.items() if e<=UP[0] and pnz(v)}
def smul(a,b):
    out={}
    for e1,c1 in a.items():
        for e2,c2 in b.items():
            e=e1+e2
            if e>UP[0]: continue
            v=pmul(c1,c2)
            prev=out.get(e)
            out[e]=v if prev is None else padd(prev,v)
    return {e:v for e,v in out.items() if pnz(v)}
def sadd(a,b,s=1):
    out={}
    for e in set(a)|set(b):
        v=padd(a.get(e,pzero()),b.get(e,pzero()),s)
        if pnz(v): out[e]=v
    return scl(out)
def slead(a):
    e=min(a.keys()); return e,a[e]
def sinvp(a,order=12):
    e0,c0=slead(a)
    assert pisconst(c0),('scalar leading needed',c0)
    inv0=mp.mpf(1)/c0[0]
    r={}
    for e,c in a.items():
        if e==e0: continue
        r[e-e0]=[x*inv0 for x in c]
    res={Fr(0):pconst(1)}; term={Fr(0):pconst(1)}
    for j in range(1,order+1):
        term=smul(term,r)
        res=sadd(res,term,(-1)**j)
    return {e-e0:[x*inv0 for x in c] for e,c in res.items()}
def spowp(a,alpha,order=12):
    if not isinstance(alpha,Fr): alpha=Fr(alpha)
    al=mp.mpf(alpha.numerator)/alpha.denominator
    e0,c0=slead(a)
    assert pisconst(c0),('scalar leading needed',c0)
    base=c0[0]; r={}
    for e,c in a.items():
        if e==e0: continue
        r[e-e0]=[x/base for x in c]
    res={Fr(0):pconst(1)}; term={Fr(0):pconst(1)}
    for j in range(1,order+1):
        term=smul(term,r)
        coef=mp.binomial(al,j)
        res=sadd(res,{e:[x*coef for x in c] for e,c in term.items()})
    fac=base**al
    return {e+e0*alpha:[x*fac for x in c] for e,c in res.items()}
def pow_int(a,n):
    r=cs(mp.mpf(1))
    for _ in range(n): r=smul(r,a)
    return r
def negs(a): return {e:[-x for x in c] for e,c in a.items()}
def cs(c): return {Fr(0):pconst(c)}
def ys():
    o=pzero()
    if DEG>1: o[1]=mp.mpf(1)
    return {Fr(0):o}

def build(d,NW=8):
    global DEG,UP
    UP=[NW+4]; DEG=1
    def cn(n):
        a=comb(d-2+n,n) if 0<=n else 0
        b=comb(d-2+n-1,n-1) if n>=1 else 0
        return -(mp.mpf(a)/mp.mpf(d-1)**n - mp.mpf(b)/mp.mpf(d-1)**(n-1))
    g={Fr(n):pconst(cn(n+2)) for n in range(0,NW+2)}
    phi=spowp(g,Fr(1,2),NW+4)
    L=sinvp(phi,NW+4)
    eps={}
    for n in range(1,NW+1):
        pn={Fr(0):pconst(1)}
        for _ in range(n): pn=smul(pn,L)
        cpol=pn.get(Fr(n-1),pzero())
        eps[Fr(n)]=[x/mp.mpf(n) for x in cpol]
    DEG=d; UP=[6]
    epsY={e:pconst(c[0]) for e,c in eps.items()}
    B=smul(cs(mp.mpf(1)/(d-2)),sadd(cs(1),negs(epsY)))
    oneB=sadd(cs(1),B)
    yB=sadd(ys(),B)
    eta=smul(cs(d-2),smul(epsY,sinvp(sadd(cs(d-1),negs(epsY)),14)))
    x=smul(cs(mp.mpf(2**d)/d),smul(B,spowp(oneB,-(d-1),14)))
    Bhat=smul(x,smul(cs(mp.mpf(d)/2**d),smul(pow_int(yB,d-1),sinvp(eta,14))))
    Cu=smul(x,smul(cs(mp.mpf(d*(d-1))/2**d),sadd(pow_int(yB,d-2),smul(cs(d-2),smul(spowp(oneB,d-3,14),Bhat)))))
    Fm=smul(Cu,sinvp(spowp(eta,Fr(3,2),14),18))
    Ff=sinvp(spowp(eta,Fr(1,2),14),18)
    return Fm,Ff

out={}

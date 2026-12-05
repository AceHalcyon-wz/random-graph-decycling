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
for d in (3,4,5,6):
    t0=time.time()
    Fm,Ff=build(d)
    e0=min(Fm.keys()); e0f=min(Ff.keys())
    b=[Fm.get(e0+Fr(i),[mp.mpf(0)]*DEG) for i in range(3)]
    bf=[Ff.get(e0f+Fr(i),[mp.mpf(0)]*DEG) for i in range(3)]
    al=[(e0+Fr(i))*Fr(1,2) for i in range(3)]; be=[(e0f+Fr(i))*Fr(1,2) for i in range(3)]
    def gam(x):
        if isinstance(x,Fr): x=mp.mpf(x.numerator)/x.denominator
        return mp.gamma(mp.mpf(x))
    n=[[c/gam(-al[i]) for c in b[i]] for i in range(3)]
    dn=[[c/gam(-be[i]) for c in bf[i]] for i in range(3)]
    def mf(x): return mp.mpf(x.numerator)/x.denominator if isinstance(x,Fr) else mp.mpf(x)
    s1=[mf(al[i])*(mf(al[i])+1)/2 for i in range(3)]
    s1f=[mf(be[i])*(mf(be[i])+1)/2 for i in range(3)]
    n[2]=[n[2][j]+n[0][j]*s1[0] for j in range(DEG)]
    dn[2]=[dn[2][j]+dn[0][j]*s1f[0] for j in range(DEG)]
    D0,D1,D2=dn[0][0],dn[1][0],dn[2][0]
    A0=[n[0][j]/D0 for j in range(DEG)]
    A1=[(n[1][j]*D0-n[0][j]*D1)/D0**2 for j in range(DEG)]
    A2=[(n[2][j]*D0**2-n[0][j]*D2*D0-n[1][j]*D1*D0+n[0][j]*D1**2)/D0**3 for j in range(DEG)]
    p=(d-2)/mp.mpf(d-1)
    BinA=[mp.binomial(d-1,u)*p**u*(1-p)**(d-1-u) for u in range(d)]
    P1=[(n[2][j]*D0-n[0][j]*D2)/D0**2 for j in range(DEG)]
    P2=[A2[j]-P1[j] for j in range(DEG)]
    print('d=%d  (%.1fs)  e0=%s e0f=%s'%(d,time.time()-t0,e0,e0f),flush=True)
    print('  A0     =',[mp.nstr(v,8) for v in A0],flush=True)
    print('  Bin    =',[mp.nstr(v,8) for v in BinA],flush=True)
    print('  A1 =',[mp.nstr(v,8) for v in A1],flush=True)
    print('  A2 =',[mp.nstr(v,9) for v in A2],flush=True)
    print('  sumA2=',mp.nstr(sum(A2),5),flush=True)
    print('  P1 =',[mp.nstr(v,9) for v in P1],flush=True)
    print('  P2 =',[mp.nstr(v,9) for v in P2],flush=True)
    out[d]={'A0':[str(v) for v in A0],'A1':[str(v) for v in A1],'A2':[str(v) for v in A2],'P1':[str(v) for v in P1],'P2':[str(v) for v in P2]}
json.dump(out,open('logs/r1901_ulaw1k.json','w'),indent=1)
print('done',flush=True)

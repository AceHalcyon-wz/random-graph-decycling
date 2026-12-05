# r1900: NUMERIC Puiseux analysis: 1/k correction of the u-law (A2 coefficients)
import mpmath as mp
import json, sys
from fractions import Fraction as Fr
mp.mp.dps=50

DEG=1  # polynomial degree bound in y (set per call)

def pzero(): return [mp.mpf(0)]*DEG
def padd(a,b,s=1):
    return [a[i]+s*b[i] for i in range(DEG)]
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

def smul(a,b):
    out={}
    for e1,c1 in a.items():
        for e2,c2 in b.items():
            e=e1+Fr(e2); v=pmul(c1,c2)
            prev=out.get(e,pzero())
            out[e]=padd(prev,v)
    return {e:v for e,v in out.items() if any(x!=0 for x in v)}
def sadd(a,b,s=1):
    out=dict(a)
    for e,c in b.items():
        out[e]=padd(out.get(e,pzero()),c,s)
    return {e:v for e,v in out.items() if any(x!=0 for x in v)}
def slead(a):
    e=min(a.keys()); return e,a[e]
def sinvp(a,order=12):
    e0,c0=slead(a)
    assert pisconst(c0),('needs scalar leading',c0)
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
    assert pisconst(c0),('needs scalar leading',c0)
    r={}
    base=c0[0]
    for e,c in a.items():
        if e==e0: continue
        r[e-e0]=[x/base for x in c]
    res={Fr(0):pconst(1)}; term={Fr(0):pconst(1)}
    for j in range(1,order+1):
        term=smul(term,r)
        coef=mp.binomial(al,j)
        res=sadd(res,{e:[x*coef for x in c] for e,c in term.items()})
    fac=base**al
    return {e*alpha+e0*alpha:[x*fac for x in c] for e,c in res.items()}

def neg_series(a): return {e:[-x for x in c] for e,c in a.items()}
def const_series(c): return {Fr(0):pconst(c)}
def yseries(): 
    o=pzero()
    if DEG>1: o[1]=mp.mpf(1)
    return {Fr(0):o}

def build(d,NW=8):
    global DEG
    import time; t0=time.time()
    def T(msg): print('   [%s] %.2fs'%(msg,time.time()-t0),flush=True)
    DEG=1
    from math import comb
    def cn(n):
        return -(mp.mpf(sp_comb(d-2+n,n))/mp.mpf(d-1)**n - mp.mpf(sp_comb(d-2+n-1,n-1))/mp.mpf(d-1)**(n-1))
    def sp_comb(a,b): return mp.mpf(comb(a,b)) if 0<=b<=a else mp.mpf(0)
    # series g(eps)=sum_{n>=0} c_{n+2} eps^n ; phi=sqrt(g)
    g={Fr(n):pconst(cn(n+2)) for n in range(0,NW+2)}
    phi=spowp(g,Fr(1,2),NW+4); T('phi')
    L=sinvp(phi,NW+4); T('L')
    epsc={}
    for n in range(1,NW+1):
        pn={Fr(0):pconst(1)}
        for _ in range(n): pn=smul(pn,L)
        # coefficient of eps^{n-1}
        cpol=pn.get(Fr(n-1),pzero())
        epsc[Fr(n)]=[x/mp.mpf(n) for x in cpol]
    eps=epsc; T('eps')
    # now polynomials in y
    DEG=d
    epsY={e:pconst(c[0]) for e,c in eps.items()}
    # rebuild with DEG=d
    B=smul(const_series(mp.mpf(1)/(d-2)),sadd(const_series(1),neg_series(epsY)))
    oneB=sadd(const_series(1),B)
    yB=sadd(yseries(),B)
    eta=smul(const_series(d-2),smul(epsY,sinvp(sadd(const_series(d-1),neg_series(epsY)),30))); T('eta')
    x=smul(const_series(mp.mpf(2**d)/d),smul(sadd(const_series(1),neg_series(epsY)),spowp(oneB,-(d-1),30)))
    T('x'); Bhat=smul(x,smul(const_series(mp.mpf(d)/2**d),smul(spowp(yB,d-1,30),sinvp(eta,30))))
    T('Bhat'); Cu=smul(x,smul(const_series(mp.mpf(d*(d-1))/2**d),sadd(spowp(yB,d-2,30),smul(const_series(d-2),smul(spowp(oneB,d-3,30),Bhat)))))
    T('Cu'); Fm=smul(Cu,sinvp(spowp(eta,Fr(3,2),30),40)); T('Fm')
    Ff=sinvp(spowp(eta,Fr(1,2),30),40); T('Ff')
    return Fm,Ff,eta,eps

out={}
import time
for d in (3,4,5,6):
    t0=time.time()
    Fm,Ff,eta,eps=build(d)
    print('built d=%d in %.1fs  nterms=%d'%(d,time.time()-t0,len(Fm)),flush=True)
    e0=min(Fm.keys()); e0f=min(Ff.keys())
    b=[Fm.get(e0+Fr(i),[mp.mpf(0)]*DEG) for i in range(3)]
    bf=[Ff.get(e0f+Fr(i),[mp.mpf(0)]*DEG) for i in range(3)]
    al=[(e0+Fr(i))*Fr(1,2) for i in range(3)]; be=[(e0f+Fr(i))*Fr(1,2) for i in range(3)]
    def gam(x): return mp.gamma(mp.mpf(x))
    n=[[c/gam(-al[i]) for c in b[i]] for i in range(3)]
    dn=[[c/gam(-be[i]) for c in bf[i]] for i in range(3)]
    s1=[mp.mpf(al[i])*(mp.mpf(al[i])+1)/2 for i in range(3)]
    s1f=[mp.mpf(be[i])*(mp.mpf(be[i])+1)/2 for i in range(3)]
    n[2]=[n[2][j]+n[0][j]*s1[0] for j in range(DEG)]
    dn[2]=[dn[2][j]+dn[0][j]*s1f[0] for j in range(DEG)]
    def sdiv(a,b): return [a[j]/b[j] for j in range(DEG)]
    A0=sdiv(n[0],dn[0])
    A1=[n[1][j]/dn[0][j]-n[0][j]*dn[1][j]/dn[0][j]**2 for j in range(DEG)]
    A2=[n[2][j]/dn[0][j]-n[0][j]*dn[2][j]/dn[0][j]**2-n[1][j]*dn[1][j]/dn[0][j]**2+n[0][j]*dn[1][j]**2/dn[0][j]**3 for j in range(DEG)]
    p=(d-2)/mp.mpf(d-1)
    BinA=[mp.binomial(d-1,u)*p**u*(1-p)**(d-1-u) for u in range(d)]
    print('d=%d e0=%s e0f=%s'%(d,e0,e0f),flush=True)
    print('  A0   =',[mp.nstr(v,12) for v in A0],flush=True)
    print('  Bin  =',[mp.nstr(v,12) for v in BinA],flush=True)
    print('  A0-Bin maxdiff =',mp.nstr(max(abs(A0[u]-BinA[u]) for u in range(d)),5),flush=True)
    print('  A1   =',[mp.nstr(v,10) for v in A1],flush=True)
    print('  A2   =',[mp.nstr(v,10) for v in A2],flush=True)
    print('  sum A2 =',mp.nstr(sum(A2),5),flush=True)
    # kappa^2 part separation: P1 = n2/d0 - n0*d2/d0^2 (kappa-free); P2 = -n1*d1/d0^2 + n0*d1^2/d0^3 (propto kappa^2)
    P1=[n[2][j]/dn[0][j]-n[0][j]*dn[2][j]/dn[0][j]**2 for j in range(DEG)]
    P2=[A2[j]-P1[j] for j in range(DEG)]
    print('  P1(kappa^0) =',[mp.nstr(v,10) for v in P1],flush=True)
    print('  P2/kappa^2  =',[mp.nstr(v/mp.mpf('0.739668779797')**2,10) for v in P2],flush=True)
    out[d]={'A0':[str(v) for v in A0],'A1':[str(v) for v in A1],'A2':[str(v) for v in A2],'P1':[str(v) for v in P1],'P2':[str(v) for v in P2]}
json.dump(out,open('logs/r1900_ulaw1k.json','w'),indent=1)
print('done',flush=True)

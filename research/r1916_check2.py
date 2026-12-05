# r1916: (a) high-precision check R(sigma*=beta)=2r and R'' ; (b) simple-graph MC RAW ratio
import math, itertools, json
from math import comb
try:
    import mpmath as mp
    HAVE=True
except Exception:
    HAVE=False
# ---------- (a) exact R(sigma) minimization with mpmath
if HAVE:
    mp.mp.dps=30
    d=4
    def xlnx(z):
        if z<=mp.mpf(0): return mp.mpf(0)
        return z*mp.log(z)-z
    def negF(sigma):
        beta=mp.mpf(1)/3
        b1=beta*(1-sigma); b2=beta*sigma; b3=b1; b4=1-2*beta+beta*sigma
        N1,N2,N3,N4=d*b1,d*b2,d*b3,d*b4
        need=N1+N2+N3-N4
        lo=max(mp.mpf(0),need/2); hi=min(N1,N3)
        if hi<lo: return None
        f=lambda x: -( xlnx(N1)+xlnx(N2)+xlnx(N3)+xlnx(N4)-xlnx(x)-xlnx(N1-x)-xlnx(N2)-xlnx(N3-x)-( ((N4-N1-N2-N3+2*x)/2)*mp.log(2)+xlnx((N4-N1-N2-N3+2*x)/2) ) )
        # minimize negF -> maximize F
        xopt=mp.findroot(lambda x: mp.diff(f,x), (lo+hi)/2) if hi>lo else lo
        return -f(xopt)
    def rate(sigma):
        L0=mp.mpf(d)/2*(mp.log(d)-1)
        return -(negF(mp.mpf(sigma))-L0)
    r=mp.mpf('0.3488320958')  # placeholder, recompute below
    a=mp.mpf(d)/(2*d-2); b=mp.mpf(d-2)/(2*d-2)
    rinf=-( d*b*mp.log(2)+d*a*mp.log(d*a)-d*a+(mp.mpf(d)/2)*mp.log(mp.mpf(d)/2)-mp.mpf(d)/2-a*mp.log(a)+a-d*mp.log(d)+d )
    print('r_inf(4) =',mp.nstr(rinf,20))
    for sig in ['0.3333333333333333333333','0.34','0.30']:
        Rs=rate(mp.mpf(sig))
        print('sigma=',sig,' R=',mp.nstr(Rs,20),' R-2r=',mp.nstr(Rs-2*rinf,6))
    # R'' via fine central differences
    h=mp.mpf('1e-6'); s0=mp.mpf(1)/3
    R0=rate(s0); Rp=rate(s0+h); Rm=rate(s0-h)
    R2=(Rp-2*R0+Rm)/h**2
    print('R(1/3)-2r =',mp.nstr(R0-2*rinf,10),'   R\'\' =',mp.nstr(R2,10))
    C0=(1-mp.mpf(4)/9*(-R2))**(-mp.mpf(1)/2)
    print('Laplace constant (1-(4/9)|R\'\'|)^(-1/2) =',mp.nstr(C0,10),' ratio-1 =',mp.nstr(C0-1,8))
# ---------- (b) simple-graph MC RAW ratio
class Rng:
    def __init__(self,seed): self.s=(seed&0xFFFFFFFF) or 1
    def next(self):
        x=self.s; x^=(x<<13)&0xFFFFFFFF; x^=x>>17; x^=(x<<5)&0xFFFFFFFF; self.s=x; return x
    def below(self,k): return self.next()%k
def sample_dregular(n,d,rng,swaps):
    stubs=list(range(n))*d
    for _ in range(300):
        perm=stubs[:]
        for i in range(len(perm)-1,0,-1):
            j=rng.below(i+1); perm[i],perm[j]=perm[j],perm[i]
        ok=True; es=[]; used=set()
        for i in range(0,len(perm),2):
            a,b=perm[i],perm[i+1]
            if a==b: ok=False; break
            key=(min(a,b),max(a,b))
            if key in used: ok=False; break
            used.add(key); es.append(key)
        if ok: return es
    return None
def rawratio_simple(n,d,graphs,seed=987654321):
    rng=Rng(seed); m=n//3
    sets=[sum(1<<v for v in c) for c in itertools.combinations(range(n),m)]
    Xs=[]
    while len(Xs)<graphs:
        es=sample_dregular(n,d,rng,100*d*n)
        if es is None: continue
        nb=[0]*n
        for a,b in es: nb[a]|=1<<b; nb[b]|=1<<a
        c=0
        for mb in sets:
            ok=True; mm=mb
            while mm:
                lb=mm&(-mm); v=lb.bit_length()-1; mm^=lb
                if nb[v]&mb: ok=False; break
            if ok: c+=1
        Xs.append(c)
    G=len(Xs); s1=sum(Xs); s2=sum(x*x for x in Xs)
    EX=s1/G; EX2=s2/G
    jk=[((s2-Xs[i]**2)/(G-1))/(((s1-Xs[i])/(G-1))**2) for i in range(G)]
    mj=sum(jk)/G; var=(G-1)/G*sum((x-mj)**2 for x in jk)
    return EX,EX2/(EX*EX),var**0.5
for n in [12,18,24]:
    EX,ratio,se=rawratio_simple(n,4,1200)
    print('SIMPLE d=4 n=%d: EX=%.3f ratio=%.5f+-%.5f  ratio-1=%.5f'%(n,EX,ratio,se,ratio-1))

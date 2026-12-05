# r1904: verify closed form A2(y) = -(d-2)^2/(4(d-1)^(d-1)) (1-y)^2 (1+(d-2)y)^(d-3) ; lambda_AB(k) chain
import sys, json
sys.path.insert(0,'research')
import mpmath as mp
import ulaw_lib as U
from fractions import Fraction as Fr
from math import comb
mp.mp.dps=50
def gam(x):
    if isinstance(x,Fr): x=mp.mpf(x.numerator)/x.denominator
    return mp.gamma(mp.mpf(x))
def mf(x): return mp.mpf(x.numerator)/x.denominator if isinstance(x,Fr) else mp.mpf(x)

def parts(d,NW=8,I=10):
    Fm,Ff=U.build(d,NW); DEG=U.DEG
    e0=min(Fm.keys()); e0f=min(Ff.keys()); z=[mp.mpf(0)]*DEG
    b=[Fm.get(e0+Fr(i),z) for i in range(I+1)]
    bf=[Ff.get(e0f+Fr(i),z) for i in range(I+1)]
    al=[(e0+Fr(i))*Fr(1,2) for i in range(I+1)]; be=[(e0f+Fr(i))*Fr(1,2) for i in range(I+1)]
    return b,bf,al,be,DEG

def Acoef(d):
    b,bf,al,be,DEG=parts(d)
    n=[[c/gam(-al[i]) for c in b[i]] for i in range(3)]
    dn=[[c/gam(-be[i]) for c in bf[i]] for i in range(3)]
    s1=[mf(al[i])*(mf(al[i])+1)/2 for i in range(3)]
    s1f=[mf(be[i])*(mf(be[i])+1)/2 for i in range(3)]
    n[2]=[n[2][j]+n[0][j]*s1[0] for j in range(DEG)]
    dn[2]=[dn[2][j]+dn[0][j]*s1f[0] for j in range(DEG)]
    D0,D1,D2=dn[0][0],dn[1][0],dn[2][0]
    A0=[n[0][j]/D0 for j in range(DEG)]
    A2=[(n[2][j]*D0**2-n[0][j]*D2*D0-n[1][j]*D1*D0+n[0][j]*D1**2)/D0**3 for j in range(DEG)]
    sA0=sum(A0)
    return [v/sA0 for v in A0],[v/sA0 for v in A2]

def closed_A2(d):
    c=(d-2)**2/mp.mpf(4*(d-1)**(d-1))
    p1=[mp.mpf(1),mp.mpf(-2),mp.mpf(1)]   # (1-y)^2
    m=d-3
    p2=[mp.binomial(m,j)*(d-2)**j for j in range(m+1)]  # (1+(d-2)y)^m
    out=[mp.mpf(0)]*d
    for i,a in enumerate(p1):
        for j,bb in enumerate(p2):
            if i+j<d: out[i+j]+=a*bb
    return [-c*v for v in out]

print('== closed form check A2 (d=3..12) ==',flush=True)
mx=0
for d in range(3,13):
    A0,A2=Acoef(d); cf=closed_A2(d)
    e=max(abs(A2[u]-cf[u]) for u in range(d)); mx=max(mx,e)
    print('d=%2d  maxdiff=%.1e   A2(0)=%s   closed=%s'%(d,e,mp.nstr(A2[0],10),mp.nstr(cf[0],10)),flush=True)
print('global maxdiff %.1e'%mx,flush=True)

print()
print('== corollaries: E_A2[u]=0, E_A2[u(u-1)] == -(d-2)^2/(2(d-1)^2) ==',flush=True)
for d in (3,4,5,6,7):
    A0,A2=Acoef(d)
    m1=sum(u*A2[u] for u in range(d)); m2=sum(u*(u-1)*A2[u] for u in range(d))
    print('d=%d  E_A2[u]=%s  E_A2[u(u-1)]=%s  closed=%s'%(d,mp.nstr(m1,8),mp.nstr(m2,12),mp.nstr(-mp.mpf((d-2)**2)/mp.mpf(2*(d-1)**2),12)),flush=True)

print()
print('== lambda_AB(k): series u-law vs measured ==',flush=True)
def law_series(d,k,I=10):
    b,bf,al,be,DEG=parts(d,I=I)
    kf=mp.mpf(k); N=[mp.mpf(0)]*DEG
    for i in range(len(al)):
        N=[N[j]+b[i][j]*gam(kf-al[i])/(gam(-al[i])*gam(kf+1)) for j in range(DEG)]
    s=sum(N); return [v/s for v in N]
def lamAB(d,k,P):
    m=2*k//d; dm=d*m; km=k*m
    def C(a,bb):
        if bb<0 or bb>a: return 0
        return comb(a,bb)
    def f(u): return 1.0-mp.mpf(C(dm-u,d))/C(dm,d)-mp.mpf(u*C(dm-u,d-1))/C(dm,d)
    return km*sum(P[u]*f(u) for u in range(d))
meas={20:1.99359,24:1.99689,28:1.99920,32:1.98977,36:1.99386,40:2.01028}
d=4
print('k   pred_series   pred_BinOnly   measured    meas-pred',flush=True)
chi=0.0
for k in sorted(meas):
    P=law_series(d,k)
    p=(d-2)/mp.mpf(d-1)
    Bin=[mp.binomial(d-1,u)*p**u*(1-p)**(d-1-u) for u in range(d)]
    s1=lamAB(d,k,P); s2=lamAB(d,k,Bin)
    print('%2d  %.6f     %.6f      %.5f   %+.5f'%(k,s1,s2,meas[k],meas[k]-s1),flush=True)
print()
print('== d=3 lambda_AB ==',flush=True)
meas3={15:0.93017-0.93+0.35}  # placeholder
# use batch1/batch2 d=3 lamAB values from jsonl
import json
vals={}
for fn in ('logs/r1831_rpf.jsonl','logs/r1833_rpf2.jsonl'):
    for line in open(fn):
        try: r=json.loads(line)
        except: continue
        if r.get('d')!=3: continue
        k=int(r['k']); vals.setdefault(k,[]).append((r['lamAB_pf'],r['npf']))
for k in sorted(vals):
    w=sum(n for _,n in vals[k]); m=sum(v*n for v,n in vals[k])/w
    P=law_series(3,k); s=lamAB(3,0.0*P,P) if False else None
    mB=2*k//3; dm=3*mB; km=k*mB
    def C(a,bb):
        if bb<0 or bb>a: return 0
        return comb(a,bb)
    def f(u): return 1.0-mp.mpf(C(dm-u,3))/C(dm,3)-mp.mpf(u*C(dm-u,2))/C(dm,3)
    pred=km*sum(P[u]*f(u) for u in range(3))
    print('d=3 k=%2d  pred=%.5f  measured=%.5f  diff=%+.5f'%(k,pred,m,m-pred),flush=True)

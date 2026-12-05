# r1903: finite-k u-law (self-normalized series) vs exact enumerations; lambda_AB(k) prediction vs measured
import sys, json
sys.path.insert(0,'research')
import mpmath as mp
import ulaw_lib as U
from fractions import Fraction as Fr
from math import comb
def gam(x):
    if isinstance(x,Fr): x=mp.mpf(x.numerator)/x.denominator
    return mp.gamma(mp.mpf(x))
def mf(x): return mp.mpf(x.numerator)/x.denominator if isinstance(x,Fr) else mp.mpf(x)
mp.mp.dps=40

def parts(d,NW=8,I=10):
    Fm,Ff=U.build(d,NW); DEG=U.DEG
    e0=min(Fm.keys()); e0f=min(Ff.keys())
    z=[mp.mpf(0)]*DEG
    b=[Fm.get(e0+Fr(i),z) for i in range(I+1)]
    bf=[Ff.get(e0f+Fr(i),z) for i in range(I+1)]
    al=[(e0+Fr(i))*Fr(1,2) for i in range(I+1)]; be=[(e0f+Fr(i))*Fr(1,2) for i in range(I+1)]
    return b,bf,al,be,DEG

def law(d,k,NW=8,I=10):
    b,bf,al,be,DEG=parts(d,NW,I)
    kf=mp.mpf(k); N=[mp.mpf(0)]*DEG
    for i in range(len(al)):
        N=[N[j]+b[i][j]*gam(kf-al[i])/(gam(-al[i])*gam(kf+1)) for j in range(DEG)]
    s=sum(N)
    return [v/s for v in N]

exact={(4,4):[56,580,1211,692],(4,5):[11248,99376,205659,121872],(4,6):[173776,1405068,2891823,1752620]}
print('== finite-k law (self-normalized) vs exact enumeration ==',flush=True)
for (d,k),vec in exact.items():
    tot=sum(vec); ex=[v/tot for v in vec]; P=law(d,k)
    print('d=%d k=%d maxdiff=%.2e series=%s'%(d,k,max(abs(P[u]-ex[u]) for u in range(d)),[mp.nstr(v,6) for v in P]),flush=True)
for k in (3,4,6,10,20,60,200):
    P=law(3,k); ex=[mp.mpf(k-1)/(4*k-3),(2*k-1)/mp.mpf(4*k-3),(k-1)/mp.mpf(4*k-3)]
    print('d=3 k=%3d maxdiff=%.2e series=%s'%(k,max(abs(P[u]-ex[u]) for u in range(3)),[mp.nstr(v,6) for v in P]),flush=True)

print()
print('== lambda_AB(k) prediction vs measured (d=4) ==',flush=True)
meas={20:1.99359,24:1.99689,28:1.99920,32:1.98977,36:1.99386,40:2.01028}
d=4
for k in sorted(meas):
    P=law(d,k)
    m=2*k//d; dm=d*m; km=k*m
    def C(a,b):
        if b<0 or b>a: return 0
        return comb(a,b)
    def f(u): return 1.0-mp.mpf(C(dm-u,d))/C(dm,d)-mp.mpf(u*C(dm-u,d-1))/C(dm,d)
    # two-term version
    p=(d-2)/mp.mpf(d-1)
    Bin=[mp.binomial(d-1,u)*p**u*(1-p)**(d-1-u) for u in range(d)]
    s_full=km*sum(P[u]*f(u) for u in range(d))
    s_2t=km*sum((Bin[u])*f(u) for u in range(d))
    print('k=%2d  pred_full=%.5f  pred_BinOnly=%.5f  meas=%.5f  (meas-pred_full)=%+.5f'%(k,s_full,s_2t,meas[k],meas[k]-s_full),flush=True)

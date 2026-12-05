# r1906: lambda_AB(k) with the CORRECT general count m=k(d-2)/d (d=3,4,5)
import sys, json, mpmath as mp
sys.path.insert(0,'research')
import ulaw_lib as U
from fractions import Fraction as Fr
from math import comb
mp.mp.dps=40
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
def law_series(d,k,I=10):
    b,bf,al,be,DEG=parts(d,I=I)
    kf=mp.mpf(k); N=[mp.mpf(0)]*DEG
    for i in range(len(al)):
        N=[N[j]+b[i][j]*gam(kf-al[i])/(gam(-al[i])*gam(kf+1)) for j in range(DEG)]
    s=sum(N); return [v/s for v in N]
def lamAB(d,k,P):
    # count: k A-vertices, m = k(d-2)/d B-vertices (must divide), dm = k(d-2) AB edges
    m=k*(d-2)//d; dm=d*m; km=k*m
    C=lambda a,bb: 0 if (bb<0 or bb>a) else comb(a,bb)
    f=lambda u: 1.0-mp.mpf(C(dm-u,d))/C(dm,d)-mp.mpf(u*C(dm-u,d-1))/C(dm,d)
    return km*sum(P[u]*f(u) for u in range(d))
d=3
vals={}
for fn in ('logs/r1831_rpf.jsonl','logs/r1833_rpf2.jsonl'):
    for line in open(fn):
        try: r=json.loads(line)
        except: continue
        if r.get('d')!=d: continue
        vals.setdefault(int(r['k']),[]).append((r['lamAB_pf'],r['npf']))
print('== d=3: pred vs measured (m=k/3, dm=k) ==',flush=True)
rows3=[]
for k in sorted(vals):
    w=sum(n for _,n in vals[k]); me=sum(v*n for v,n in vals[k])/w
    P=law_series(d,k); pr=lamAB(d,k,P)
    rows3.append(dict(k=k,pred=float(pr),meas=float(me)))
    print('k=%2d pred=%.6f  measured=%.5f  diff=%+.5f'%(k,pr,me,me-pr),flush=True)
print()
print('== d=3: Bin-only ==',flush=True)
p=1/2
Bin=[mp.binomial(2,u)*mp.mpf(p)**u*(1-mp.mpf(p))**(2-u) for u in range(3)]
for k in (12,21,33,45):
    print('k=%2d bin=%.6f'%(k,lamAB(d,k,Bin)),flush=True)
print()
print('== d=4 (m=k/2) recheck ==',flush=True)
meas={20:1.99359,24:1.99689,28:1.99920,32:1.98977,36:1.99386,40:2.01028}
for k in sorted(meas):
    P=law_series(4,k); pr=lamAB(4,k,P); print('k=%2d pred=%.6f meas=%.5f res=%+.5f'%(k,pr,meas[k],meas[k]-pr),flush=True)
print()
print('== d=5 (m=3k/5) sanity: limit should be 4.5 ==',flush=True)
for k in (20,50,100,200):
    kk=k- k%5
    P=law_series(5,kk); print('k=%3d pred=%.6f'%(kk,lamAB(5,kk,P)),flush=True)

# r1905: consolidated verification for R1670 (u-law 2nd order)
import sys, json, mpmath as mp
sys.path.insert(0,'research')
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
    sA0=sum(A0); return [v/sA0 for v in A0],[v/sA0 for v in A2]
def closed_A2(d):
    c=(d-2)**2/mp.mpf(4*(d-1)**(d-1))
    p1=[mp.mpf(1),mp.mpf(-2),mp.mpf(1)]
    m=d-3; p2=[mp.binomial(m,j)*(d-2)**j for j in range(m+1)]
    out=[mp.mpf(0)]*d
    for i,a in enumerate(p1):
        for j,bb in enumerate(p2):
            if i+j<d: out[i+j]+=a*bb
    return [-c*v for v in out]
def law_series(d,k,I=10):
    b,bf,al,be,DEG=parts(d,I=I)
    kf=mp.mpf(k); N=[mp.mpf(0)]*DEG
    for i in range(len(al)):
        N=[N[j]+b[i][j]*gam(kf-al[i])/(gam(-al[i])*gam(kf+1)) for j in range(DEG)]
    s=sum(N); return [v/s for v in N]
out={}
print('== (1) A0 vs Bin(d-1,(d-2)/(d-1)) ==',flush=True)
w={}
for d in range(3,10):
    A0,A2=Acoef(d); p=(d-2)/mp.mpf(d-1)
    Bin=[mp.binomial(d-1,u)*p**u*(1-p)**(d-1-u) for u in range(d)]
    e=max(abs(A0[u]-Bin[u]) for u in range(d))
    w['d%d'%d]=mp.nstr(e,3); print('d=%d maxdiff=%s'%(d,mp.nstr(e,3)),flush=True)
out['A0_vs_Bin']=w
print()
print('== (2) A2 vs closed form, and exact rationals ==',flush=True)
tab={}
for d in range(3,13):
    A0,A2=Acoef(d); cf=closed_A2(d)
    e=max(abs(A2[u]-cf[u]) for u in range(d))
    tab['d%d'%d]=mp.nstr(e,3)
print('max over d=3..12 of maxdiff: %s'%mp.nstr(max(mp.mpf(v) for v in tab.values()),3),flush=True)
out['A2_vs_closed']=tab
for d in range(3,8):
    A0,A2=Acoef(d)
    rat=[Fr(mp.nstr(mp.mpf(v),20)).limit_denominator(10**7) for v in A2]
    assert all(abs(mp.mpf(r.numerator)/r.denominator-mp.mpf(A2[u]))<mp.mpf('1e-30') for u,r in enumerate(rat))
    print('d=%d A2 rationals: '%d + str([str(r) for r in rat]),flush=True)
print()
print('== (3) finite-k P_k vs exact enumeration / exact formula ==',flush=True)
E4={4:[56,580,1211,692],5:[11248,99376,205659,121872],6:[173776,1405068,2891823,1752620]}
D4={4:2539,5:438155,6:6223287}
fk={}
for k in (4,5,6):
    P=law_series(4,k); ex=[mp.mpf(v)/D4[k] for v in E4[k]]
    m=max(abs(P[u]-ex[u]) for u in range(4)); fk['d4_k%d'%k]=mp.nstr(m,3)
    print('d=4 k=%d  maxdiff=%s  series=%s'%(k,mp.nstr(m,3),[mp.nstr(x,6) for x in P]),flush=True)
fk3={}
for k in (4,6,10,20,60,200):
    P=law_series(3,k); ex=[mp.mpf(k-1)/(4*k-3),mp.mpf(2*k-1)/(4*k-3),mp.mpf(k-1)/(4*k-3)]
    m=max(abs(P[u]-ex[u]) for u in range(3)); fk3['k%d'%k]=mp.nstr(m,3)
    print('d=3 k=%3d maxdiff=%s'%(k,mp.nstr(m,3)),flush=True)
out['finite_k']={'d4':fk,'d3':fk3}
print()
print('== (4) d=4 k=20..40: P_k, lambda_AB vs measured ==',flush=True)
meas={20:1.99359,24:1.99689,28:1.99920,32:1.98977,36:1.99386,40:2.01028}
def lamAB(d,k,P):
    m=2*k//d; dm=d*m; km=k*m
    C=lambda a,bb: 0 if (bb<0 or bb>a) else comb(a,bb)
    f=lambda u: 1.0-mp.mpf(C(dm-u,d))/C(dm,d)-mp.mpf(u*C(dm-u,d-1))/C(dm,d)
    return km*sum(P[u]*f(u) for u in range(d))
p=2/mp.mpf(3); Bin=[mp.binomial(3,u)*p**u*(1-p)**(3-u) for u in range(4)]
rows=[]
for k in sorted(meas):
    P=law_series(4,k); a=lamAB(4,k,P); b=lamAB(4,k,Bin)
    rows.append(dict(k=k,P=[float(x) for x in P],pred=float(a),predBin=float(b),meas=meas[k],res=meas[k]-float(a)))
    print('k=%2d pred=%.6f bin=%.6f meas=%.5f res=%+.5f'%(k,a,b,meas[k],meas[k]-a),flush=True)
out['lamAB_d4']=rows
print()
print('== (5) 1/k coefficient of u-law: E_A2[u], E_A2[u(u-1)] ==',flush=True)
for d in range(3,8):
    A0,A2=Acoef(d)
    m1=sum(u*A2[u] for u in range(d)); m2=sum(u*(u-1)*A2[u] for u in range(d))
    print('d=%d  E_A2[u]=%s  E_A2[u(u-1)]=%s  closed=%s'%(d,mp.nstr(m1,6),mp.nstr(m2,10),mp.nstr(-mp.mpf((d-2)**2)/mp.mpf(2*(d-1)**2),10)),flush=True)
json.dump(out,open('logs/r1905_ulaw_verify.json','w'),indent=1)
print('saved logs/r1905_ulaw_verify.json',flush=True)

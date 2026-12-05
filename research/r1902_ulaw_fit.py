# r1902: finite-k law vs exact enumeration + A2 rational identification (d=3..9)
import sys, json
sys.path.insert(0,'research')
import mpmath as mp
import ulaw_lib as U
from fractions import Fraction as Fr
def mf(x): return mp.mpf(x.numerator)/x.denominator if isinstance(x,Fr) else mp.mpf(x)
def gam(x):
    if isinstance(x,Fr): x=mp.mpf(x.numerator)/x.denominator
    return mp.gamma(mp.mpf(x))

def parts(d,NW=8):
    Fm,Ff=U.build(d,NW); DEG=U.DEG
    e0=min(Fm.keys()); e0f=min(Ff.keys())
    I=8
    z=[mp.mpf(0)]*DEG
    b=[Fm.get(e0+Fr(i),z) for i in range(I+1)]
    bf=[Ff.get(e0f+Fr(i),z) for i in range(I+1)]
    al=[(e0+Fr(i))*Fr(1,2) for i in range(I+1)]; be=[(e0f+Fr(i))*Fr(1,2) for i in range(I+1)]
    return b,bf,al,be,DEG

def law(d,k,NW=8):
    b,bf,al,be,DEG=parts(d,NW)
    kf=mp.mpf(k); N=[mp.mpf(0)]*DEG; D=mp.mpf(0)
    for i in range(len(al)):
        N=[N[j]+b[i][j]*gam(kf-al[i])/(gam(-al[i])*gam(kf+1)) for j in range(DEG)]
        D+=bf[i][0]*gam(kf-be[i])/(gam(-be[i])*gam(kf+1))
    return [N[j]/D for j in range(DEG)]

exact={(4,4):[56,580,1211,692],(4,5):[11248,99376,205659,121872],(4,6):[173776,1405068,2891823,1752620]}
print('== finite-k law vs exact enumeration ==',flush=True)
for (d,k),vec in exact.items():
    tot=sum(vec); ex=[v/tot for v in vec]; P=law(d,k)
    print('d=%d k=%d maxdiff=%.2e'%(d,k,max(abs(P[u]-ex[u]) for u in range(d))),flush=True)
    print('   series %s'%[mp.nstr(v,7) for v in P],flush=True)
    print('   exact  %s'%[round(v,7) for v in ex],flush=True)
for k in (3,6,10,20,60,200):
    P=law(3,k); ex=[mp.mpf(k-1)/(4*k-3),(2*k-1)/mp.mpf(4*k-3),(k-1)/mp.mpf(4*k-3)]
    print('d=3 k=%3d maxdiff=%.2e  series %s'%(k,max(abs(P[u]-ex[u]) for u in range(3)),[mp.nstr(v,9) for v in P]),flush=True)

print('== A2 rational identification ==',flush=True)
res={}
for d in range(3,10):
    b,bf,al,be,DEG=parts(d)
    n=[[c/gam(-al[i]) for c in b[i]] for i in range(3)]
    dn=[[c/gam(-be[i]) for c in bf[i]] for i in range(3)]
    s1=[mf(al[i])*(mf(al[i])+1)/2 for i in range(3)]
    s1f=[mf(be[i])*(mf(be[i])+1)/2 for i in range(3)]
    n[2]=[n[2][j]+n[0][j]*s1[0] for j in range(DEG)]
    dn[2]=[dn[2][j]+dn[0][j]*s1f[0] for j in range(DEG)]
    D0,D1,D2=dn[0][0],dn[1][0],dn[2][0]
    A0=[n[0][j]/D0 for j in range(DEG)]
    A1=[(n[1][j]*D0-n[0][j]*D1)/D0**2 for j in range(DEG)]
    A2=[(n[2][j]*D0**2-n[0][j]*D2*D0-n[1][j]*D1*D0+n[0][j]*D1**2)/D0**3 for j in range(DEG)]
    sA0=sum(A0)
    A0=[v/sA0 for v in A0]; A1=[v/sA0 for v in A1]; A2=[v/sA0 for v in A2]
    p=(d-2)/mp.mpf(d-1)
    Bin=[mp.binomial(d-1,u)*p**u*(1-p)**(d-1-u) for u in range(d)]
    rats=[]
    for v in A2:
        if abs(v)<1e-25: rats.append('0'); continue
        best=None
        for den in (10**3,10**4,10**5,10**6,10**7):
            f=Fr(float(v)).limit_denominator(den)
            if abs(mp.mpf(f.numerator)/f.denominator-v)<1e-13: best=f; break
        rats.append(str(best) if best else mp.nstr(v,14))
    print('d=%d  A1max=%.1e  A2=%s'%(d,max(abs(v) for v in A1),rats),flush=True)
    print('     A0-Bin maxdiff=%.1e'%max(abs(A0[u]-Bin[u]) for u in range(d)),flush=True)
    res[d]={'A2':rats,'A2num':[str(v) for v in A2],'A0':[str(v) for v in A0],'Bin':[str(v) for v in Bin]}
json.dump(res,open('logs/r1902_ulawA2.json','w'),indent=1)
print('done',flush=True)

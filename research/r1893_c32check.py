# r1893: large-k check of analytic c_{3/2} for lambda^A_pf
import json, math
from mpmath import mp, mpf, binomial, sqrt, gamma
mp.dps = 50
KAP = gamma(mpf(1)/4)/(4*gamma(mpf(3)/4))
def hcoef(j,d,p):
    if p<j: return mpf(0)
    s=mpf(0)
    for t in range(0,p-j+1):
        m=p-j-t
        s+=binomial(mpf(1)/2-j,t)*(binomial(2*m,m)/mpf(4)**m)*mpf(d-2)**m
    return mpf(d-1)**j*s
def hcoefF(d,p):
    s=mpf(0)
    for t in range(0,p+1):
        m=p-t
        s+=binomial(mpf(1)/2,t)*(binomial(2*m,m)/mpf(4)**m)*mpf(d-2)**m
    return s
def V(j,d,k):
    n1=k*(d-1); s=mpf(0)
    if j=='F':
        for p in range(k,0,-1):
            h=hcoefF(d,p) if p>=0 else mpf(0)
            if h: s+=p*h*math.comb(n1,k-p)
    else:
        for p in range(k,j-1,-1):
            h=hcoef(j,d,p)
            if h: s+=p*h*math.comb(n1,k-p)
    return s
def lam(d,k):
    V0=V('F',d,k); R1=V(1,d,k)/V0; R2=V(2,d,k)/V0
    return R1/2+R2/4, R1, R2
def c32(d,kap):
    kk=mpf(kap); num=sp=None
    # closed form from sympy: sqrt(2)kap(16d^2k^2-135d^2-96d k^2+765d+144k^2-990)/(288 sqrt((d-1)/(d-2))(d^2-3d+2))
    return sqrt(mpf(2))*kk*(16*d*d*kk**2-135*d*d-96*d*kk**2+765*d+144*kk**2-990)/(288*sqrt(mpf(d-1)/(d-2))*(d*d-3*d+2))
out={}
for d in (3,4,5):
    rows=[]
    for k in (100,200,400,800,1600):
        L,R1,R2=lam(d,k)
        c=sqrt(mpf(2)*(d-2)/(d-1)); h1=-c*(d-3)/(3*(d-2))
        P=(mpf(3)/8-KAP**2/2)*c*h1; Q=mpf(3)/8*c**2; cA=P-Q/2
        t=1/sqrt(k)
        pred=mpf(3)/4+KAP*c*t+cA*t**2
        res=L-pred
        rows.append(dict(k=k,lam=float(L),res=float(res),resk=float(res*k**mpf(1.5))))
        print("d=%d k=%4d res*k^1.5=%+.6f"%(d,k,float(res*k**mpf(1.5))),flush=True)
    a=float(c32(d,float(KAP)))
    print("d=%d analytic c_3/2 = %+.6f"%(d,a),flush=True)
    out[str(d)]=dict(rows=rows,analytic=a)
json.dump(out,open('logs/r1893_c32.json','w'),indent=1)

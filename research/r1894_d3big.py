# r1894: big-k exact series for d=3 (and d=4) to pin down the k^{-3/2} coefficients
import json, math
from mpmath import mp, mpf, sqrt, gamma, binomial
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
            h=hcoefF(d,p)
            if h: s+=p*h*math.comb(n1,k-p)
    else:
        for p in range(k,j-1,-1):
            h=hcoef(j,d,p)
            if h: s+=p*h*math.comb(n1,k-p)
    return s
def A_B(d):
    c=sqrt(mpf(2)*(d-2)/(d-1)); h1=-c*(d-3)/(3*(d-2))
    b1=(mpf(3)/8-KAP**2/2)*c*h1-mpf(3)/8*c**2   # B_1
    b2=(mpf(3)/8-KAP**2/2)*c*h1*2-mpf(3)/8*c**2*2  # B_2 = 2B_1? check below
    return c,h1,b1
for d in (3,4):
    c,h1,b1=A_B(d)
    print("d=%d c=%.9f kc=%.9f h1=%.9f B1=%.9f"%(d,float(c),float(KAP*c),float(h1),float(b1)),flush=True)
    ks=[200,400,800,1600] if d==3 else [100,200,400,800]
    data=[]
    for k in ks:
        V0=V('F',d,k); R1=V(1,d,k)/V0; R2=V(2,d,k)/V0
        t=1/sqrt(k)
        B1=(mpf(3)/8-KAP**2/2)*c*h1-mpf(3)/8*c**2
        B2=(mpf(3)/8-KAP**2/2)*c*h1*2-mpf(3)/8*c**2*2
        y1=(R1-1)*sqrt(k)-(KAP*c+B1*t)
        y2=(R2-1)*sqrt(k)-(2*KAP*c+B2*t)
        data.append((k,float(R1),float(R2),float(y1*k),float(y2*k)))  # y_i*k = C_i + D_i k^{-1/2}+...
        print("  k=%4d R1-1=%.10e R2-1=%.10e  C1_est=%+.6f C2_est=%+.6f"%(k,float(R1-1),float(R2-1),float(y1*k),float(y2*k)),flush=True)
    json.dump(data,open('logs/r1894_d%d.json'%d,'w'))

# r1897: extra numeric checks for gamma1,gamma2 (d=5 k=800, d=6 k=100..400)
import math, json
from mpmath import mp, mpf, sqrt, gamma, binomial
mp.dps=50
KAP=gamma(mpf(1)/4)/(4*gamma(mpf(3)/4))
def hcoef(j,dd,p):
    if p<j: return mpf(0)
    s=mpf(0)
    for t in range(0,p-j+1):
        m=p-j-t
        s+=binomial(mpf(1)/2-j,t)*(binomial(2*m,m)/mpf(4)**m)*mpf(dd-2)**m
    return mpf(dd-1)**j*s
def hcoefF(dd,p):
    s=mpf(0)
    for t in range(0,p+1):
        m=p-t
        s+=binomial(mpf(1)/2,t)*(binomial(2*m,m)/mpf(4)**m)*mpf(dd-2)**m
    return s
def V(j,dd,kk):
    n1=kk*(dd-1); s=mpf(0)
    if j=='F':
        for p in range(kk,0,-1):
            h=hcoefF(dd,p)
            if h: s+=p*h*math.comb(n1,kk-p)
    else:
        for p in range(kk,j-1,-1):
            h=hcoef(j,dd,p)
            if h: s+=p*h*math.comb(n1,kk-p)
    return s
out=[]
for dd,ks in [(5,[800]),(6,[100,200,300,400])]:
    c=sqrt(mpf(2)*(dd-2)/(dd-1)); h1n=-c*(dd-3)/(3*(dd-2))
    B1=(mpf(3)/8-KAP**2/2)*c*h1n; B2=2*B1-mpf(3)/8*c**2*2
    for kk in ks:
        V0=V('F',dd,kk); R1=V(1,dd,kk)/V0; R2=V(2,dd,kk)/V0
        t=1/sqrt(kk)
        C1=((R1-1)*sqrt(kk)-(KAP*c+B1*t))*kk
        C2=((R2-1)*sqrt(kk)-(2*KAP*c+B2*t))*kk
        print('d=%d k=%4d C1=%+.6f C2=%+.6f'%(dd,kk,float(C1),float(C2)),flush=True)
        out.append(dict(d=dd,k=kk,C1=float(C1),C2=float(C2)))
json.dump(out,open('logs/r1897_extra.json','w'),indent=1)

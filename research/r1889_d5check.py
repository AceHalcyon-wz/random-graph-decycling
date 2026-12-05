
import sys
from mpmath import mp, mpf, binomial, sqrt, gamma
sys.stdout.reconfigure(encoding='utf-8')
mp.dps = 60
KAP = gamma(mpf(1)/4)/(4*gamma(mpf(3)/4))

def hcoef(j, d, p):
    if p < j: return mpf(0)
    s = mpf(0)
    for t in range(0, p-j+1):
        m = p-j-t
        s += binomial(mpf(1)/2 - j, t) * (binomial(2*m, m)/mpf(4)**m) * mpf(d-2)**m
    return mpf(d-1)**j * s

def hcoefF(d, p):
    s = mpf(0)
    for t in range(0, p+1):
        m = p-t
        s += binomial(mpf(1)/2, t) * (binomial(2*m, m)/mpf(4)**m) * mpf(d-2)**m
    return s

def V(j, d, k, cache):
    n1 = k*(d-1)
    key = (j,d)
    if key not in cache:
        cache[key] = {}
    tab = cache[key]
    s = mpf(0); c = mpf(1)
    for p in range(k, 0, -1):
        if p >= (j if j != 'F' else 0):
            if p not in tab:
                tab[p] = hcoefF(d,p) if j=='F' else hcoef(j,d,p)
            h = tab[p]
            if h != 0: s += p*h*c
        if k-p+1 == 0: break
        c = c*mpf(n1-k+p)/mpf(k-p+1)
    return s

d=5
cache={}
for k in (800,1600,2400,3200):
    V0=V('F',d,k,cache); R1=V(1,d,k,cache)/V0; R2=V(2,d,k,cache)/V0
    t=1/sqrt(k)
    c=sqrt(mpf(2)*(d-2)/(d-1)); h1=-c*(d-3)/(3*(d-2))
    A1=KAP*c; A2=2*KAP*c
    B1=(mpf(3)/8-KAP**2/2)*c*h1-(mpf(3)/8)*c**2*0
    B2=2*(mpf(3)/8-KAP**2/2)*c*h1-(mpf(3)/8)*c**2*2
    print("d5 k=%4d (R1-1)sqrtk=%.6f pred1=%.6f | (R2-1)sqrtk=%.6f pred2=%.6f"%(k, float((R1-1)*sqrt(k)), float(A1+B1*t), float((R2-1)*sqrt(k)), float(A2+B2*t)), flush=True)
print("A1",float(A1),"A2",float(A2),"B1",float(B1),"B2",float(B2))

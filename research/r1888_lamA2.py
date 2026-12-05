
# r1888: second-order law of lambda^A_pf(k) = R1/2 + R2/4, and residual structure
import json, math
from mpmath import mp, mpf, binomial, sqrt, gamma, pi, mpmathify

mp.dps = 40
KAP = gamma(mpf(1)/4)/(4*gamma(mpf(3)/4))   # 0.7396687798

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
    if j == 'F':
        hf = cache.setdefault(('F', d), {})
        get = lambda p: hf.setdefault(p, hcoefF(d, p))
    else:
        hj = cache.setdefault(('h', j, d), {})
        get = lambda p: hj.setdefault(p, hcoef(j, d, p))
    s = mpf(0); c = mpf(1)
    for p in range(k, 0, -1):
        if p >= (j if j != 'F' else 0):
            h = get(p)
            if h != 0: s += p*h*c
        c = c*mpf(n1-k+p)/mpf(k-p+1) if (k-p+1) != 0 else mpf(0)
    return s

def law(d, k):
    c = sqrt(mpf(2)*(d-2)/(d-1))
    h1 = -c*(d-3)/(3*(d-2))
    P = (mpf(3)/8 - KAP**2/2)*c*h1
    Q = mpf(3)/8*c**2
    cA = P - Q/2
    t = 1/sqrt(k)
    return mpf(3)/4 + KAP*c*t + cA*t**2, cA, KAP*c

ks = [8,10,12,16,20,24,30,40,50,60,80,100,110,120,150,200]
out = {}
for d in (3,4,5,6):
    cache = {}
    rows = []
    for k in ks:
        V0 = V('F', d, k, cache)
        R1 = V(1, d, k, cache)/V0
        R2 = V(2, d, k, cache)/V0
        lam = R1/2 + R2/4
        pred, cA, kc = law(d, k)
        res = lam - pred
        rows.append(dict(k=k, lam=float(lam), pred=float(pred), res=float(res),
                         res_k32=float(res*k**mpf(1.5)), res_k2=float(res*k**2)))
        print("d=%d k=%4d lam=%.10f pred=%.10f res=%+.3e res*k^1.5=%+.6f"%(d,k,float(lam),float(pred),float(res),float(res*k**mpf(1.5))), flush=True)
    out[str(d)] = rows
json.dump(out, open("logs/r1888_lamA2.json","w"), indent=1)
print("KAP", float(KAP))
for d in (3,4,5,6):
    c = math.sqrt(2*(d-2)/(d-1)); h1 = -c*(d-3)/(3*(d-2))
    P = (0.375 - float(KAP)**2/2)*c*h1; Q = 0.375*c*c; cA = P - Q/2
    print("d=%d c=%.9f kc=%.9f h1=%.9f cA=%.9f"%(d,c,float(KAP)*c,h1,cA))

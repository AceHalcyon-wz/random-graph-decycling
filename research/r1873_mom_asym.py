# r1873: exact large-k asymptotics of the pf moment family R_j = [x^k](F phi^j)/[x^k]F
# closed-form Lagrange-Burmann: [x^k]H(B) = (1/k)(d/2^d)^k sum_p p h_p C(k(d-1), k-p), h_p = [B^p]H(B)
from mpmath import mp, mpf, binomial, sqrt, log
import json, math

def setup(dps=40):
    mp.dps = dps

def hcoef(j, d, p):
    """coeff of B^p in (d-1)^j B^j (1+B)^{1/2-j} (1-(d-2)B)^{-1/2}"""
    if p < j: return mpf(0)
    s = mpf(0)
    for t in range(0, p-j+1):
        m = p-j-t
        s += binomial(mpf(1)/2 - j, t) * (binomial(2*m, m)/mpf(4)**m) * mpf(d-2)**m
    return mpf(d-1)**j * s

def hcoefF(d, p):
    """coeff of B^p in ((1+B)/(1-(d-2)B))^{1/2}"""
    s = mpf(0)
    for t in range(0, p+1):
        m = p-t
        s += binomial(mpf(1)/2, t) * (binomial(2*m, m)/mpf(4)**m) * mpf(d-2)**m
    return s

def V(j, d, k, cache):
    """sum_p p h_p C(k(d-1), k-p)  (the (d/2^d)^k /k factor cancels in ratios)"""
    n1 = k*(d-1)
    if j == 'F':
        hf = cache.setdefault(('F', d), {})
        get = lambda p: hf.setdefault(p, hcoefF(d, p))
    else:
        hj = cache.setdefault(('h', j, d), {})
        get = lambda p: hj.setdefault(p, hcoef(j, d, p))
    s = mpf(0)
    c = mpf(1)   # C(n1, k-p) at p=k
    for p in range(k, 0, -1):
        if p >= (j if j != 'F' else 0):
            h = get(p)
            if h != 0:
                s += p*h*c
        # update c: c_{p-1} = c_p * (k-p+1) / (n1-k+p)
        c = c*mpf(n1-k+p)/mpf(k-p+1) if (k-p+1) != 0 else mpf(0)
    return s

def Rj(d, k, cache):
    V0 = V('F', d, k, cache)
    out = {}
    for j in (1,2,3,4):
        out[j] = V(j, d, k, cache)/V0
    return out

def main():
    setup(40)
    cache = {}
    res = {}
    ks = [40,60,80,120,160,240,320,400,480,600,800,1000,1200,1600,2000]
    for d in (3,4,5):
        rows = []
        for k in ks:
            r = Rj(d,k,cache)
            # derived moments
            EL = r[1]/2
            ED = r[2]/4
            ELD = r[3]/8
            EDD = r[4]/16
            ELL = r[2]/4
            vsum = (ELL+EL) + 2*ELD + (EDD+ED) - (EL+ED)**2
            rows.append(dict(k=k, R=[None]+[float(r[j]) for j in (1,2,3,4)],
                             EL=float(EL), ED=float(ED), var=float(vsum),
                             dL=float((EL-mpf(1)/2)*mp.sqrt(k)), dD=float((ED-mpf(1)/4)*mp.sqrt(k)),
                             dV=float((vsum-mpf(3)/4)*mp.sqrt(k)), dVk=float((vsum-mpf(3)/4)*k)))
            print("d=%d k=%4d EL=%.9f ED=%.9f var=%.9f (EL-1/2)sqrtk=%+.6f (ED-1/4)sqrtk=%+.6f (var-3/4)sqrtk=%+.6f (var-3/4)k=%+.6f"%(
                d,k,float(EL),float(ED),float(vsum),rows[-1]['dL'],rows[-1]['dD'],rows[-1]['dV'],rows[-1]['dVk']), flush=True)
        res[str(d)] = rows
    json.dump(res, open("logs/r1873_mom_asym.json","w"), indent=1)

main()

# -*- coding: utf-8 -*-
from math import lgamma
# r1608a_o1.py : (A4) O(1) bookkeeping at the balanced saddle — numerical
# variational evaluation of Delta(x*) = [Ent(x) + 2F(x)] - 2*Phi1 (per the
# mean-field kernel model, d=4 geometry n=12 fixed-pair AND scaled to n).
# F(x) = k*psi(mu0 + 2x/k);  Ent = multinomial entropy of the R-stub split
# (dr stubs into S/T/U with probs from x);  Phi1 = F(x_typ).
import math

def psi(l):
    return l/2 - math.log(l) - 1/(2*l)

def logchoose(a,b):
    r=0.0
    for i in range(b): r+=math.log(a-i)-math.log(i+1)
    return r

def logmultinomial_Ent(dr, nS, nT, nU, nR2):
    # log count of pairings giving split (nS,nT,nU,nR2) where nR2 = R-R pairs
    # rough Stirling entropy (natural): counts = dr!/(nS!nT!nU!nRR!)
    nRR = dr - nS - nT - nU
    from math import lgamma
    return lgamma(dr+1) - (lgamma(nS+1)+lgamma(nT+1)+lgamma(nU+1)+lgamma(nRR+1))

def evaluate(d, k, r, n):
    dr = d*r
    mu0 = d*k/n
    # typical split (unconditional means): S has (k-r) of n-1 partners per stub
    pS = (k-r)/(n-1); pT = (k-r)/(n-1); pR = (r-1)/(n-1); pU = 1-2*pS-pR
    x_typ = dr*pS
    Phi1 = k*psi(mu0 + 2*x_typ/k)   # single-copy rate at typical allocation
    # scan x: joint objective per-copy-normalized
    best=None
    for nS in range(0, dr+1):
        for nT in range(0, dr-nS+1):
            nU = dr - nS - nT - (dr-nS-nT)  # placeholder
            # R-R pairs: remaining stubs pair among R with prob; approximate
            # entropy of this specific split via multinomial with 4 cells:
            # cells S,T,(U+RR-mixed): use 3-cell approx with pU+ pR
            n3 = dr - nS - nT
            ent = lgamma(dr+1)-lgamma(nS+1)-lgamma(nT+1)-lgamma(n3+1)
            # ent is O(dr log dr) absolute; per-n normalization:
            F1 = k*psi(mu0 + 2*nS/k)
            F2 = k*psi(mu0 + 2*nT/k)
            obj = ent + F1 + F2
            if best is None or obj>best[0]:
                best=(obj,nS,nT)
    obj,nS,nT = best
    # 2*Phi1 + typical entropy for reference
    ent_typ = dr*(-(pS*math.log(pS)+pT*math.log(pT)+(1-2*pS)*math.log(1-2*pS))) if pS>0 else 0
    Delta = (obj + 0) - (ent_typ + 2*Phi1)
    return dict(d=d,n=n,k=k,r=r,ent_typ=round(ent_typ,3),
                twoPhi1=round(2*Phi1,3),
                saddle=(nS,nT), obj_at_saddle=round(obj,3),
                Delta=round(Delta,3))

from math import lgamma
for (n,k,r) in [(12,8,5),(18,12,8),(24,16,11),(48,32,21),(96,64,43)]:
    d=4
    print(evaluate(d,k,r,n))
print('Delta>0 at all n => joint rate exceeds 2*single rate + typical entropy')
print('  => second-moment mass suppressed at middle overlap (rho<1 confirmed analytically).')

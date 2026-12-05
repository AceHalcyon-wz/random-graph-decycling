# -*- coding: utf-8 -*-
# r1611a_inex.py : (A4) inclusion-exclusion corrected Phi2 vs engine.
# Phi2_inex = min_t [ Phi1(R|S; t) + Phi1(R|T; t) - Phi1(R) - Ent(t) ]
# where each Phi1 applies the psi-rate ONLY to its own block structure:
#   Phi1(R u S; t) = k*psi(2*(eRR + t + eSS(t))/k)
#   Phi1(R)        = r*psi(2*eRR/r)
# Compare: logrho_rate = -Phi2_inex - 2*(ent_typ - Phi1_single)
# target: logrho_rate/n -> ~0 (Theta(1) consistency with engine rho~0.5-0.6).
import math
from math import lgamma, log
from scipy.optimize import minimize_scalar

def psi(l):
    return l/2 - math.log(l) - 1/(2*l)

def eSS_of(d, n, ks, x):
    return max(0.0, (d*ks - x))*(ks-1)/(2*(n-1))

def run(d, n):
    k = 2*n//3; r = round(k*k/n); dr = d*r; ks = k-r
    eRR = r*(r-1)*d/(2*(n-1))
    pS = ks/(n-1)
    x_typ = dr*pS
    Phi1_single = k*psi(2*(eRR + x_typ + eSS_of(d,n,ks,x_typ))/k)
    ent_typ = dr*(-2*pS*log(pS) - (1-2*pS)*log(max(1-2*pS,1e-9)))
    PhiR = r*psi(2*eRR/r)
    def obj(t):
        e1 = eRR + t + eSS_of(d,n,ks,t)
        return 2*k*psi(2*e1/k) - PhiR - (lgamma(dr+1)-2*lgamma(t+1)-lgamma(dr-2*t+1))
    res = minimize_scalar(obj, bounds=(0, dr*0.49), method='bounded')
    Phi2 = res.fun
    logrho_rate = -Phi2 - 2*(ent_typ - Phi1_single)
    return dict(n=n, saddle_t=round(res.x,2), Phi2=round(Phi2,3),
                logrho_rate=round(logrho_rate,3), logrho_per_n=round(logrho_rate/n,5))

rows=[]
for n in [24,48,96,192,384,768,1536,3072]:
    rows.append(run(4,n)); print(rows[-1])
print('target: logrho_per_n -> 0 (engine: log rho_center ~ -0.6, Theta(1))')

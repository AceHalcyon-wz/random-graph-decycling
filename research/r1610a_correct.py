# -*- coding: utf-8 -*-
# r1610a_correct.py : (A4) corrected-object variational evaluation.
# Joint prob p(r) ~ max_gamma [ Ent(gamma) - F1(gamma) - F2(gamma) ]
#   => joint rate Phi2 = min_gamma [ F1 + F2 - Ent ].
# Single-copy prob p0 ~ exp(+Ent_typ - F(x_typ)) => Phi1_eff = F(x_typ) - Ent_typ,
# per-copy. Second-moment condition at middle overlap (r = k^2/n):
#   p(r) <=? p0^2 * C  <=>  min[F1+F2-Ent] >=? 2(F(x_typ)-ent_typ)  (rate level)
# Evaluate numerically with corrected F (S-budget first-order), d=4, k=2n/3.
import math
from math import lgamma, log
from scipy.optimize import minimize_scalar

def psi(l):
    return l/2 - math.log(l) - 1/(2*l)

def eSS_of(d, n, ks, nS):
    return max(0.0,(d*ks - nS))*(ks-1)/(2*(n-1))

def Fcopy(d, n, k, r, x):
    ks = k - r
    eRR = r*(r-1)*d/(2*(n-1))
    e1 = eRR + x + eSS_of(d,n,ks,x)
    return k*psi(2*e1/k)

def ent3(dr, nS, nT):
    n3 = dr - nS - nT
    if nS < 0 or nT < 0 or n3 < 0: return -1e18
    return lgamma(dr+1)-lgamma(nS+1)-lgamma(nT+1)-lgamma(n3+1)

def run(d, n):
    k = 2*n//3; r = round(k*k/n); dr = d*r; ks = k-r
    pS = ks/(n-1); pT = pS
    x_typ = dr*pS
    eRR = r*(r-1)*d/(2*(n-1))
    eSS_typ = eSS_of(d,n,ks,x_typ)
    Phi1 = Fcopy(d,n,k,r,x_typ)                     # single-copy rate
    ent_typ = dr*(-2*pS*log(pS) - (1-2*pS)*log(max(1-2*pS,1e-9)))
    # corrected object: min over diagonal gamma_S=gamma_T=t of [F1+F2-Ent]
    def obj(t):
        return 2*Fcopy(d,n,k,r,t) - ent3(dr,t,t)
    res = minimize_scalar(obj, bounds=(0, dr*0.9), method='bounded')
    Phi2 = res.fun
    gap = Phi2 - 2*Phi1          # >0 => joint suppressed relative to p0^2 * e^{2ent}
    # full comparison including entropies: log p(r) ~ Ent - F1 - F2 at saddle;
    # log p0 ~ ent_typ - Phi1.  rho ~ exp( [max Ent' - F1 - F2] - 2[ent_typ - Phi1] )
    logrho_rate = (-Phi2) - 2*(ent_typ - Phi1)
    return dict(n=n, saddle_t=round(res.x,2), Phi1=round(Phi1,3),
                Phi2=round(Phi2,3), rate_gap=round(gap,3),
                logrho_rate=round(logrho_rate,3))

rows=[]
for n in [24,48,96,192,384,768,1536]:
    rows.append(run(4,n)); print(rows[-1])
import numpy as np
ns=np.array([r['n'] for r in rows]); g=np.array([r['rate_gap'] for r in rows])
A=np.vstack([ns.astype(float),np.ones_like(ns)]).T
coef,_,_,_=np.linalg.lstsq(A,g,rcond=None)
print(f'rate_gap ~ a*n+b: a={coef[0]:.5f} b={coef[1]:.2f}')
print('rate_gap/n:', [round(r['rate_gap']/r['n'],5) for r in rows])
print('logrho_rate (per engine check vs rho_center measured 0.5-0.6):')
print('  log(0.55) =', round(math.log(0.55),3), ' vs logrho_rate/n ->',
      [round(r['logrho_rate']/r['n'],5) for r in rows])

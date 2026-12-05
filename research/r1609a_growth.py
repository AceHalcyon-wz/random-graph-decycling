# -*- coding: utf-8 -*-
# r1609a_growth.py : (A4) Delta(n) growth-order calibration with S-S/T-T
# first-order correction folded into F.
# Corrected copy rate: internal edges of copy 1 given (nS, nT):
#   e1 = eRR + nS + eSS, where eRR ~ Bin-mean r(r-1)d/(2(n-1)),
#   eSS ~ (k-r)(k-r-1)d/(2(n-1)) — INDEPENDENT of the split at first order,
#   but the split shifts the S-stub budget: S has d(k-r) stubs; nS of them go
#   to R, leaving d(k-r)-nS within+S-out; fraction (k-r-1)/(n-1) of the
#   remaining pair inside S: eSS(nS) = (d(k-r)-nS)*(k-r-1)/(2(n-1)).
# Fold: mu1(nS) = 2*(eRR + nS + eSS(nS))/k  (now with correct nS-dependence).
import math
from math import lgamma, log
from scipy.optimize import minimize_scalar

def psi(l):
    return l/2 - math.log(l) - 1/(2*l)

def rates(d, n, k, r, nS, nT):
    eRR = r*(r-1)*d/(2*(n-1))
    ks = k-r
    eSS = max(0.0,(d*ks - nS))*(ks-1)/(2*(n-1))
    eTT = max(0.0,(d*ks - nT))*(ks-1)/(2*(n-1))
    e1 = eRR + nS + eSS
    e2 = eRR + nT + eTT
    return k*psi(2*e1/k), k*psi(2*e2/k)

def ent3(dr, nS, nT):
    n3 = dr - nS - nT
    if nS<0 or nT<0 or n3<0: return -1e18
    return lgamma(dr+1)-lgamma(nS+1)-lgamma(nT+1)-lgamma(n3+1)

def saddle_and_delta(d, n):
    k = 2*n//3; r = round(k*k/n); dr = d*r
    ks = k-r
    pS = ks/(n-1); pT = ks/(n-1)
    x_typ = dr*pS
    eRR = r*(r-1)*d/(2*(n-1))
    eSS_typ = d*ks*(1-pS)*(ks-1)/(2*(n-1))
    Phi1 = k*psi(2*(eRR + x_typ + eSS_typ)/k)
    ent_typ = dr*(-2*pS*math.log(pS) - (1-2*pS)*math.log(max(1-2*pS,1e-12)))
    def obj(t):  # t = nS = nT on the balanced diagonal (R1606)
        F1,F2 = rates(d,n,k,r,t,t)
        return -(ent3(dr,t,t) + F1 + F2)   # minimize negative = maximize
    res = minimize_scalar(obj, bounds=(0, dr), method='bounded')
    val = -res.fun
    return dict(n=n, saddle_t=round(res.x,2), Delta=round(val-(ent_typ+2*Phi1),3),
                ent_typ=round(ent_typ,2), twoPhi1=round(2*Phi1,2))

rows=[]
for n in [24,48,96,192,384,768,1536,3072,6144]:
    rows.append(saddle_and_delta(4,n))
    print(rows[-1])
# growth-order fit: Delta vs log n and sqrt n
import numpy as np
ns=np.array([r['n'] for r in rows]); ds=np.array([r['Delta'] for r in rows])
for name,basis in [('log n',np.log(ns)),('sqrt n',np.sqrt(ns)),('n',ns.astype(float))]:
    A=np.vstack([basis,np.ones_like(basis)]).T
    coef,res_,rank,sv=np.linalg.lstsq(A,ds,rcond=None)
    pred=A@coef
    ss=((ds-pred)**2).sum(); sst=((ds-ds.mean())**2).sum()
    print(f'fit Delta ~ a*{name}+b: a={coef[0]:.3f} b={coef[1]:.2f} R2={1-ss/sst:.4f}')
print('per-n normalized: Delta/n ->', [round(r['Delta']/r['n'],5) for r in rows])

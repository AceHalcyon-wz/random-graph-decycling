# -*- coding: utf-8 -*-
from fractions import Fraction
from math import comb, factorial
import sys
sys.path.insert(0,'research')
d=4; L=3
# tau series: tau = d z (1+tau)^{d-1}; solve order 8 by fixed point on series
N=9
tau=[Fraction(0)]*N
for it in range(200):
    # compute (1+tau)^{d-1}
    p=[Fraction(1)]
    for _ in range(d-1):
        q=[Fraction(0)]*(len(p)+1)
        for i,a in enumerate(p):
            q[i]+=a; q[i+1]+=a
        p=q
    new=[Fraction(0)]*N
    for i in range(N-1):
        new[i+1]=d*p[i]
    if new==tau: break
    tau=new
print('tau series:', [str(t) for t in tau[:7]])
# Phi = (d)_2 (1+tau)^{d-2} = 12 (1+tau)^2
def poly_mul(a,b):
    q=[Fraction(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): q[i+j]+=x*y
    return q
def compose(coe, tser):
    # sum coe[a] t^a
    N=len(tser); res=[Fraction(0)]*N
    pw=[Fraction(1)]+[Fraction(0)]*(N-1)
    for a,c in enumerate(coe):
        if c:
            for i in range(N): res[i]+=c*pw[i]
        pw=poly_mul(pw,tser)[:N]
    return res
cs=[12*comb(2,a) for a in range(3)]
F=compose(cs,tau)
Phi=F
for _ in range(L-1): Phi=poly_mul(Phi,F)[:N]
print('[z^5]Phi^3 =', Phi[5], float(Phi[5]))
# Lagrange formula sum
s=5
tot=0.0
p=[1]
for _ in range(L):
    q=[0]*(len(p)+len(cs)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(cs): q[i+j]+=a*b
    p=q
print('poly of Phi^L in t:', p)
for a,c in enumerate(p):
    if c and a>0 and 0<=s-a<=(d-1)*s:
        val=c*(a/s)*d**s*comb((d-1)*s, s-a)
        print(' a=%d c=%d term=%.6g'%(a,c,val)); tot+=val
print('Lagrange sum =', tot, float(tot))
print('Z_T = C(n-L,s)s!*coef: n=12 ->', comb(9,5)*factorial(5)*Phi[5])

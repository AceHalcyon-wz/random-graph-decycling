# -*- coding: utf-8 -*-
"""Check whether R = N - X^2, viewed as a quadratic form in the 15 partition sums Z_pi,
is positive semidefinite (which would give R>=0 unconditionally for positive weights)."""
import sympy as sp, itertools
import numpy as np

# variables
names = ['s','puv','pab','pua','pub','pva','pvb','q0','q1','q2','tu','tv','ta','tb','h']
pats = {
 's':(0,1,2,3),
 'puv':(0,0,1,2),'pab':(0,1,2,2),'pua':(0,1,0,2),'pub':(0,1,2,0),'pva':(0,1,1,2),'pvb':(0,1,2,1),
 'q0':(0,0,1,1),'q1':(0,1,0,1),'q2':(0,1,1,0),
 'tu':(0,1,1,1),'tv':(0,1,0,0),'ta':(0,0,1,0),'tb':(0,0,0,1),
 'h':(0,0,0,0),
}
z = {k: sp.Symbol(k) for k in names}
def isnotX(p): return p[0]!=p[1]
def isnotY(p): return p[2]!=p[3]
def isBAD(p):
    if p[0]==p[1] or p[2]==p[3]: return False
    if p[0]==p[2] and p[1]==p[3]: return False   # D1
    if p[0]==p[3] and p[1]==p[2]: return False   # D2
    return True
Z = sum(z.values())
ZnotX = sum(z[k] for k in names if isnotX(pats[k]))
ZnotY = sum(z[k] for k in names if isnotY(pats[k]))
ZBAD  = sum(z[k] for k in names if isBAD(pats[k]))
ZD1 = z['q1']; ZD2 = z['q2']
N = sp.expand(ZnotX*ZnotY - Z*ZBAD)
X = sp.expand(ZD1-ZD2)
R = sp.expand(N - X**2)
print('ZBAD members:', [k for k in names if isBAD(pats[k])])
print('ZnotX members:', [k for k in names if isnotX(pats[k])])
print('R =', R)
# quadratic form matrix
v = sp.Matrix([z[k] for k in names])
Hm = sp.zeros(15,15)
poly = sp.Poly(R, *[z[k] for k in names])
for mon, c in poly.terms():
    e = list(mon)
    i = e.index(2) if 2 in e else None
    if sum(e)==2:
        # find indices
        idx = [j for j in range(15) if e[j]>0]
        if len(idx)==1:
            Hm[idx[0],idx[0]] += c
        else:
            i1,i2 = idx
            Hm[i1,i2] += sp.Rational(c,2); Hm[i2,i1] += sp.Rational(c,2)
print('quadratic form matrix rank', Hm.rank())
ev = Hm.eigenvals()
print('eigenvalues (symbolic):')
for k,m in ev.items():
    print('  ', sp.N(k,6), 'mult', m)
np.set_printoptions(suppress=True, precision=5)
print('numpy eigenvalues:', np.linalg.eigvalsh(np.array(Hm.tolist(),dtype=float)))

# -*- coding: utf-8 -*-
"""Rank-structure of R = N - X^2 as quadratic form in the 15 partition sums."""
import sympy as sp, numpy as np
names = ['s','puv','pab','pua','pub','pva','pvb','q0','q1','q2','tu','tv','ta','tb','h']
pats = {'s':(0,1,2,3),'puv':(0,0,1,2),'pab':(0,1,2,2),'pua':(0,1,0,2),'pub':(0,1,2,0),'pva':(0,1,1,2),'pvb':(0,1,2,1),
 'q0':(0,0,1,1),'q1':(0,1,0,1),'q2':(0,1,1,0),'tu':(0,1,1,1),'tv':(0,1,0,0),'ta':(0,0,1,0),'tb':(0,0,0,1),'h':(0,0,0,0)}
z = {k: sp.Symbol(k) for k in names}
def isnotX(p): return p[0]!=p[1]
def isnotY(p): return p[2]!=p[3]
def isBAD(p):
    if p[0]==p[1] or p[2]==p[3]: return False
    if p[0]==p[2] and p[1]==p[3]: return False
    if p[0]==p[3] and p[1]==p[2]: return False
    return True
Z = sum(z.values()); ZnotX = sum(z[k] for k in names if isnotX(pats[k]))
ZnotY = sum(z[k] for k in names if isnotY(pats[k]))
ZBAD = sum(z[k] for k in names if isBAD(pats[k]))
R = sp.expand(ZnotX*ZnotY - Z*ZBAD - (z['q1']-z['q2'])**2)
v = sp.Matrix([z[k] for k in names])
Hm = sp.zeros(15,15)
poly = sp.Poly(R, *[z[k] for k in names])
for mon, c in poly.terms():
    e = list(mon)
    if sum(e)==2:
        idx=[j for j in range(15) if e[j]>0]
        if len(idx)==1: Hm[idx[0],idx[0]] += c
        else:
            i1,i2=idx; Hm[i1,i2]+=sp.Rational(c,2); Hm[i2,i1]+=sp.Rational(c,2)
# kernel basis
ns = Hm.nullspace()
print('kernel dim', len(ns))
for b in ns:
    nz = [(names[i], b[i]) for i in range(15) if b[i]!=0]
    print('  kernel vec:', nz)
# row space: find 5 independent rows
rows=[]; 
for i in range(15):
    r = Hm[i,:]
    if r.is_zero: continue
    # test independence
    M = sp.Matrix.vstack(*[x for x in rows]+[r]) if rows else sp.Matrix(r)
    if M.rank() > len(rows): rows.append(r)
print('num independent rows', len(rows))
for r in rows:
    print('  row:', [(names[i], r[i]) for i in range(15) if r[i]!=0])

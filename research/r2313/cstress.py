# -*- coding: utf-8 -*-
"""Stress-test the D-C cross term C>=0 for T_c = Z_A Z_B - n Z."""
import random, sympy as sp, sys, itertools
from fastclass import fast_classes
t=sp.symbols('t')

def delete(H,h): return [e for k,e in enumerate(H) if k!=h]
def contract(H,nv,h):
    i,j=H[h]; keep=[v for v in range(nv) if v!=j]; idx={v:k for k,v in enumerate(keep)}
    E=[]
    for k,(x,y) in enumerate(H):
        if k==h: continue
        x=i if x==j else x; y=i if y==j else y
        if x==y: continue
        E.append((idx[x],idx[y]))
    return E,nv-1

def vec(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand(n+b+cc), sp.expand(n+a+cc), n, sp.expand(n+a+b+cc+e)

def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    co=sp.Poly(P,t).all_coeffs()
    return 1 if all(c>=0 for c in co) else -1

def check(H,nv,only_nonterminal=True):
    bad=[]; tested=0
    for h,(i,j) in enumerate(H):
        if only_nonterminal and (i<3 or j<3): continue
        H0=delete(H,h); H1,n1=contract(H,nv,h)
        X0,Y0,N0,Z0=vec(fast_classes(H0,nv)); X1,Y1,N1,Z1=vec(fast_classes(H1,n1))
        C=sp.expand(X0*Y1+X1*Y0-N0*Z1-N1*Z0)
        tested+=1
        if signP(C)<0: bad.append((h,sp.factor(C)))
    return tested,bad

def rand_simple(n,m):
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    return random.sample(allp,m)

def rand_multi(n,m):
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    return [random.choice(allp) for _ in range(m)]

if __name__=='__main__':
    random.seed(20261106)
    tests=0; fails=0; ex=[]
    def run(H,nv,tag):
        global tests,fails
        tt,bad=check(H,nv)
        tests+=tt
        if bad:
            fails+=1
            if len(ex)<10: ex.append((tag,nv,H,bad[:2]))
    # simple random
    for _ in range(110):
        n=random.randint(5,8)
        m=random.randint(n-1,min(n+7,len([(i,j) for i in range(n) for j in range(i+1,n)])))
        run(rand_simple(n,m),n,'simple')
    # multigraphs
    for _ in range(60):
        n=random.randint(5,7); m=random.randint(n-1,10)
        run(rand_multi(n,m),n,'multi')
    # structured
    run([(i,j) for i in range(6) for j in range(i+1,6)],6,'K6')  # 15 edges, 2^15 DP heavy but ok
    # K_{3,m} with terminals on side of 3
    for mm in (4,5):
        H=[(i,3+j) for i in range(3) for j in range(mm)]
        run(H,3+mm,'K3,%d'%mm)
    # prisms, wheels
    run([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)],6,'prism')
    run([(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)],5,'W4')
    # grid 3x3
    run([(0,1),(1,2),(3,4),(4,5),(6,7),(7,8),(0,3),(3,6),(1,4),(4,7),(2,5),(5,8)],9,'grid3x3')
    print('edges tested',tests,'graphs with a bad edge',fails)
    for tag,nv,H,bad in ex:
        print('FAIL',tag,'nv',nv,'H',H)
        for h,f in bad: print('   h',h,str(f)[:200])

# -*- coding: utf-8 -*-
"""Deletion-contraction cross term for T_c=(a+c)(b+c)-ne.
For edge h not incident to terminals: X_H = X_0 + t X_1.
Test C = A0B1+A1B0-N0E1-N1E0 >= 0 coefficientwise."""
import random, sympy as sp
from deficit_struct import classes, find
t=sp.symbols('t')

def contract(H,nv,h):
    i,j=H[h]; m=list(range(nv)); m[j]=i
    E=[]
    for k,(x,y) in enumerate(H):
        if k==h: continue
        x,y=m[x],m[y]
        if x==y: continue   # loop -> would be a cycle; only for forests
        E.append((x,y))
    # relabel 0..nv-2 preserving terminals among first 3
    return E, nv-1

def delete(H,nv,h):
    return [e for k,e in enumerate(H) if k!=h], nv

def sign(P):
    P=sp.expand(P)
    if P==0: return 'zero'
    co=sp.Poly(P,t).all_coeffs()
    return 'nonneg' if all(c>=0 for c in co) else 'HASNEG'

def test(H,nv,verbose=False):
    bad=[]
    for h,(i,j) in enumerate(H):
        if i<3 or j<3: continue
        H0,n0=delete(H,nv,h); H1,n1=contract(H,nv,h)
        c0=classes(H0,n0); c1=classes(H1,n1)
        A0=c0['a']+c0['c']; B0=c0['b']+c0['c']; N0=c0['n']; E0=c0['e']
        A1=c1['a']+c1['c']; B1=c1['b']+c1['c']; N1=c1['n']; E1=c1['e']
        C=sp.expand(A0*B1+A1*B0-N0*E1-N1*E0)
        s=sign(C)
        if s=='HASNEG': bad.append((h,sp.factor(C)))
        if verbose: print(' edge',h,'C sign',s, sp.factor(C) if s=='HASNEG' else '')
    return bad

def rand_graph(n,m,p=0.5):
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allp)
    E=allp[:m]
    # ensure nonterminal edges exist
    return E,n

if __name__=='__main__':
    from deficit_struct import named
    print('--- named ---')
    for name,(H,nv) in named().items():
        bad=test(H,nv,verbose=False)
        print(name,'bad edges:',[(h,str(f)) for h,f in bad])
    print('--- random ---')
    random.seed(1)
    fails=0; tot=0
    for trial in range(120):
        n=random.randint(5,7)
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        m=random.randint(n-1,min(len(allp),n+3))
        k=random.randint(0,max(0,m-3))
        E=allp[:k]+allp[k+3:m+3] if m+3<=len(allp) else allp
        E=E[:m]
        nv=n
        bad=test(E,nv)
        tot+=1
        if bad:
            fails+=1
            if fails<=6: print(' trial',trial,'n',n,'E',E,'bad',[(h,str(f)[:120]) for h,f in bad[:2]])
    print('random graphs with nonneg cross term',tot-fails,'/',tot)

# -*- coding: utf-8 -*-
"""Generalized certificate trees: contract/delete ANY edge; marks may coincide.
Verifies T_c(H,marks)=T0+t^2 T1+t C and C>=0 at every node, base m=0."""
import random, sympy as sp
from general_dc import classes_marks, delete, contract, vec
t=sp.symbols('t')

def Tfrom(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand((n+b+cc)*(n+a+cc)-n*(n+a+b+cc+e))

def nonneg(P):
    P=sp.expand(P)
    if P==0: return True
    return all(c>=0 for c in sp.Poly(P,t).all_coeffs())

st={'nodes':0,'cross':0,'neg':0,'base':0}
def prove(H,nv,marks,depth=0):
    st['nodes']+=1
    if not H:
        st['base']+=1
        P=Tfrom(classes_marks(H,nv,marks)); assert nonneg(P); return P
    h=0
    H0=delete(H,h); H1,n1,idx=contract(H,nv,h)
    marks1=tuple(idx[m] if m!=H[h][1] else idx[H[h][0]] for m in marks)
    X0,Y0,N0,Z0=vec(classes_marks(H0,nv,marks))
    X1,Y1,N1,Z1=vec(classes_marks(H1,n1,marks1))
    C=sp.expand(X0*Y1+X1*Y0-N0*Z1-N1*Z0)
    st['cross']+=1
    if not nonneg(C):
        st['neg']+=1
        print('  NEG C at depth',depth,'H',H,'marks',marks,'h',h,'C',sp.factor(C)[:100])
    P0=prove(H0,nv,marks,depth+1); P1=prove(H1,n1,marks1,depth+1)
    P=sp.expand(P0+t**2*P1+t*C)
    Pt=Tfrom(classes_marks(H,nv,marks))
    assert sp.expand(P-Pt)==0, (H,marks)
    return P

if __name__=='__main__':
    tests={
     'K4':([(i,j) for i in range(4) for j in range(i+1,4)],4),
     'K5':([(i,j) for i in range(5) for j in range(i+1,5)],5),
     'K6':([(i,j) for i in range(6) for j in range(i+1,6)],6),
     'Q3':([(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],8),
     'K33':([(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)],6),
     'grid3x3':([(0,1),(1,2),(3,4),(4,5),(6,7),(7,8),(0,3),(3,6),(1,4),(4,7),(2,5),(5,8)],9),
     'C6':([(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)],6),
    }
    for name,(H,nv) in tests.items():
        st.update({'nodes':0,'cross':0,'neg':0,'base':0})
        P=prove(H,nv,(0,1,2))
        print(name,'marks(0,1,2) nodes',st['nodes'],'cross',st['cross'],'neg',st['neg'],'base',st['base'])
    print('--- random graphs, random marks ---')
    random.seed(20261106)
    bad=0
    for trial in range(40):
        n=random.randint(3,6)
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        m=random.randint(1,min(len(allp),8))
        H=random.sample(allp,m)
        marks=tuple(random.randrange(n) for _ in range(3))
        st.update({'nodes':0,'cross':0,'neg':0,'base':0})
        P=prove(H,n,marks)
        if st['neg']: bad+=1; print(' FAIL',n,H,marks,st)
    print('random trees with C-neg:',bad,'/40')

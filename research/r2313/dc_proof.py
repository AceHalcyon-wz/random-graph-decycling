# -*- coding: utf-8 -*-
"""Full D-C certificate tree: T_c(H)=T_0+t^2 T_1+t C, base = all edges terminal-incident.
Verifies identity and nonnegativity of every C on the tree (uses the C>=0 lemma)."""
import random, sympy as sp
from fastclass import fast_classes
t=sp.symbols('t')

def Tc(H,nv):
    c=fast_classes(H,nv)
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand((n+b+cc)*(n+a+cc)-n*(n+a+b+cc+e))

def nonneg(P):
    P=sp.expand(P)
    if P==0: return True
    return all(c>=0 for c in sp.Poly(P,t).all_coeffs())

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

stats={'nodes':0,'cross':0,'crossneg':0,'base':0}
def prove(H,nv,depth=0):
    stats['nodes']+=1
    bad=[h for h,(i,j) in enumerate(H) if i>=3 and j>=3]
    if not bad:
        stats['base']+=1
        P=Tc(H,nv); assert nonneg(P)
        return P
    h=bad[0]
    H0=delete(H,h); H1,n1=contract(H,nv,h)
    X0,Y0,N0,Z0=vec(fast_classes(H0,nv)); X1,Y1,N1,Z1=vec(fast_classes(H1,n1))
    C=sp.expand(X0*Y1+X1*Y0-N0*Z1-N1*Z0)
    stats['cross']+=1
    if not nonneg(C): stats['crossneg']+=1; print('  C NEG at node',depth,H,h,sp.factor(C)[:120])
    P0=prove(H0,nv,depth+1); P1=prove(H1,n1,depth+1)
    P=sp.expand(P0+t**2*P1+t*C)
    Pt=Tc(H,nv)
    assert sp.expand(P-Pt)==0
    return P

if __name__=='__main__':
    from deficit_struct import named
    import time
    tests=[('K5',named()['K5']),('K6',([(i,j) for i in range(6) for j in range(i+1,6)],6)),
           ('Q3',named()['Q3']),('K33',named()['K33']),('W4',named()['W4']),('C6',named()['C6']),
           ('grid3x3',([(0,1),(1,2),(3,4),(4,5),(6,7),(7,8),(0,3),(3,6),(1,4),(4,7),(2,5),(5,8)],9)),
           ('K3,5',([(i,3+j) for i in range(3) for j in range(5)],8)),
           ('K4,4',([(i,4+j) for i in range(4) for j in range(4)],8))]
    for name,(H,nv) in tests:
        stats.update({'nodes':0,'cross':0,'crossneg':0,'base':0})
        st=time.time()
        P=prove(H,nv)
        print(name,'OK  nodes',stats['nodes'],'cross',stats['cross'],'neg',stats['crossneg'],
              'base',stats['base'],'time %.1fs'%(time.time()-st))
    print('--- random trees ---')
    random.seed(11)
    for k in range(8):
        n=random.randint(5,7); allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        m=random.randint(n-1,min(len(allp),n+4))
        H=random.sample(allp,m)
        stats.update({'nodes':0,'cross':0,'crossneg':0,'base':0})
        P=prove(H,n)
        print(' rand',k,'n',n,'m',m,'nodes',stats['nodes'],'neg',stats['crossneg'],'base',stats['base'])

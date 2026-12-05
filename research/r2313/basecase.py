# -*- coding: utf-8 -*-
"""Base case: all edges terminal-incident. Product formula over factors."""
import random, sympy as sp
from fastclass import fast_classes
t=sp.symbols('t')

def nonneg(P):
    P=sp.expand(P)
    if P==0: return True
    return all(c>=0 for c in sp.Poly(P,t).all_coeffs())

def Tfromvec(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand((n+b+cc)*(n+a+cc)-n*(n+a+b+cc+e))

def factor_star(S,m,par=1):
    # returns (g,alpha,beta,gamma,eps) with terminal labels 0=u,1=v,2=w
    g=1; al=be=ga=0; eps=0
    # neutral: empty or single edge to one terminal (multiplicity m[term])
    g=1+sum(m.get(x,0)*t for x in S)
    if 0 in S and 1 in S: al=m[0]*m[1]*t*t
    if 1 in S and 2 in S: be=m[1]*m[2]*t*t
    if 0 in S and 2 in S: ga=m[0]*m[2]*t*t
    if 0 in S and 1 in S and 2 in S: eps=m[0]*m[1]*m[2]*t**3
    return sp.expand(g),sp.expand(al),sp.expand(be),sp.expand(ga),sp.expand(eps)

def factor_core(muv,mvw,muw):
    g=sp.Integer(1); al=muv*t; be=mvw*t; ga=muw*t
    eps=t*t*(muv*mvw+muv*muw+mvw*muw)
    return sp.expand(g),sp.expand(al),sp.expand(be),sp.expand(ga),sp.expand(eps)

def multiply(fac):
    G=sp.Integer(1);A=sp.Integer(1);B=sp.Integer(1);C=sp.Integer(1);E=sp.Integer(1)
    for g,al,be,ga,eps in fac:
        G=sp.expand(G*g); A=sp.expand(A*(g+al)); B=sp.expand(B*(g+be)); C=sp.expand(C*(g+ga)); E=sp.expand(E*(g+al+be+ga+eps))
    n=G; a=sp.expand(A-G); b=sp.expand(B-G); cc=sp.expand(C-G)
    e=sp.expand(E-A-B-C+2*G)
    return {'n':n,'a':a,'b':b,'c':cc,'e':e}

def random_base_graph(kmax=6):
    # build actual graph: terminals 0,1,2; nonterminal vertices with random neighborhood
    random.seed()
    H=[]; nv=3
    muv,mvw,muw=[random.choice([0,0,1]) for _ in range(3)]
    for _ in range(muv): H.append((0,1))
    for _ in range(mvw): H.append((1,2))
    for _ in range(muw): H.append((0,2))
    fac=[factor_core(muv,mvw,muw)]
    for i in range(random.randint(0,4)):
        S=[x for x in (0,1,2) if random.random()<0.5]
        if not S: S=[random.choice([0,1,2])]
        for x in S: H.append((x,nv))
        fac.append(factor_star(S,{x:1 for x in S}))
        nv+=1
    return H,nv,fac

print('--- product formula vs direct enumeration ---')
random.seed(3)
for trial in range(15):
    H,nv,fac=random_base_graph()
    c1=fast_classes(H,nv)
    c2=multiply(fac)
    ok=all(sp.expand(c1[k]-c2[k])==0 for k in 'nabce')
    print(trial,'nv',nv,'m',len(H),'ok',ok, 'T>=0',nonneg(Tfromvec(c1)))
    if not ok:
        print('   ',{k:sp.expand(c1[k]-c2[k]) for k in 'nabce'}); break

print('--- big random factor products ---')
M=sp.Integer
bad=0
for trial in range(300):
    k=random.randint(1,25)
    fac=[]
    # core with random multiplicities 0..2
    muv,mvw,muw=[random.randint(0,2) for _ in range(3)]
    fac.append(factor_core(muv,mvw,muw))
    for _ in range(k):
        S=[x for x in (0,1,2) if random.random()<0.6]
        if not S: S=[random.choice([0,1,2])]
        m={x:random.randint(1,2) for x in S}
        fac.append(factor_star(S,m))
    c=multiply(fac)
    P=Tfromvec(c)
    if not nonneg(P):
        bad+=1
        if bad<=3: print('BASE NEG',trial,'factors',k,'mcore',(muv,mvw,muw)); 
print('big random products with negative T_c:',bad,'/300')

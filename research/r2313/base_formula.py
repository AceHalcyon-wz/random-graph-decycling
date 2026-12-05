# -*- coding: utf-8 -*-
"""Leaf lemma and corrected base-family closed formula (connector sums with cycle exclusion)."""
import random, sympy as sp, itertools
from fastclass import fast_classes
t=sp.symbols('t')

def Tc_from(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand((n+b+cc)*(n+a+cc)-n*(n+a+b+cc+e))

def base_formula(H,nv,marks=(0,1,2)):
    # base graph: every nonterminal vertex adjacent only to terminals; multiplicities 1 (simple)
    u,v,w=marks
    G=sp.Integer(1); al=[]; be=[]; ga=[]; ep=[]
    for x in range(nv):
        if x in marks: continue
        S=set()
        for (i,j) in H:
            if i==x and j in marks: S.add(j)
            if j==x and i in marks: S.add(i)
        g=1+len(S)*t
        G=sp.expand(G*g)
        al.append(sp.expand(t*t) if (u in S and v in S) else sp.Integer(0))
        be.append(sp.expand(t*t) if (v in S and w in S) else sp.Integer(0))
        ga.append(sp.expand(t*t) if (u in S and w in S) else sp.Integer(0))
        ep.append(sp.expand(t**3) if (u in S and v in S and w in S) else sp.Integer(0))
    # products over all except index
    def prod_except(arr,idx):
        P=sp.Integer(1)
        for k,(x) in enumerate(range(nv)):
            pass
        return P
    # recompute with g list
    gs=[]
    for x in range(nv):
        if x in marks: continue
        S=set()
        for (i,j) in H:
            if i==x and j in marks: S.add(j)
            if j==x and i in marks: S.add(i)
        gs.append(1+len(S)*t)
    def others(i):
        P=sp.Integer(1)
        for k,g in enumerate(gs):
            if k!=i: P=sp.expand(P*g)
        return P
    n=G
    a=sum(sp.expand(al[i]*others(i)) for i in range(len(gs)))
    b=sum(sp.expand(be[i]*others(i)) for i in range(len(gs)))
    cc=sum(sp.expand(ga[i]*others(i)) for i in range(len(gs)))
    e=sum(sp.expand(ep[i]*others(i)) for i in range(len(gs)))
    for i in range(len(gs)):
        for j in range(len(gs)):
            if i==j: continue
            term=sp.expand((al[i]*be[j]+al[i]*ga[j]+be[i]*ga[j])*others(i)*0)  # placeholder
    # two-connector terms need product over all except i,j
    def others2(i,j):
        P=sp.Integer(1)
        for k,g in enumerate(gs):
            if k!=i and k!=j: P=sp.expand(P*g)
        return P
    for i in range(len(gs)):
        for j in range(len(gs)):
            if i==j: continue
            pair=sp.expand(al[i]*be[j]+al[i]*ga[j]+be[i]*ga[j])
            if pair!=0:
                e=sp.expand(e+pair*others2(i,j))
    return {'n':n,'a':sp.expand(a),'b':sp.expand(b),'c':sp.expand(cc),'e':sp.expand(e)}

def is_base(H,nv,marks=(0,1,2)):
    for (i,j) in H:
        if i not in marks and j not in marks: return False
    return True

print('--- base formula vs exact ---')
random.seed(5)
okall=True
for trial in range(30):
    nv=random.randint(4,7); marks=(0,1,2)
    H=[]
    for x in range(3,nv):
        S=[y for y in marks if random.random()<0.6]
        if not S: S=[random.choice(marks)]
        for y in S: H.append((x,y))
    # also terminal-terminal edges
    for (i,j) in [(0,1),(1,2),(0,2)]:
        if random.random()<0.4: H.append((i,j))
    if not is_base(H,nv): continue
    c1=fast_classes(H,nv); c2=base_formula(H,nv)
    ok=all(sp.expand(c1[k]-c2[k])==0 for k in 'nabce')
    if not ok:
        okall=False
        print('MISMATCH',nv,H)
        for k in 'nabce': print('  ',k,sp.expand(c1[k]-c2[k]))
        break
print('base formula all match:',okall)

print('--- leaf lemma ---')
okall=True
for trial in range(15):
    nv=random.randint(4,7)
    allp=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    m=random.randint(nv-1,min(len(allp),nv+3))
    H=random.sample(allp,m)
    # find a leaf x not in marks(0,1,2)
    deg={v:0 for v in range(nv)}
    for (i,j) in H: deg[i]+=1; deg[j]+=1
    leaves=[x for x in range(3,nv) if deg[x]==1]
    if not leaves: continue
    x=leaves[0]
    H2=[(i,j) for (i,j) in H if i!=x and j!=x]
    # relabel: remove x, keep 0..nv-2
    keep=[v for v in range(nv) if v!=x]; idx={v:k for k,v in enumerate(keep)}
    H3=[(idx[i],idx[j]) for (i,j) in H2]
    T1=Tc_from(fast_classes(H,nv)); T2=sp.expand((1+t)**2*Tc_from(fast_classes(H3,nv-1)))
    if sp.expand(T1-T2)!=0:
        okall=False; print('LEAF FAIL',nv,H,'x',x); break
print('leaf lemma all match:',okall)

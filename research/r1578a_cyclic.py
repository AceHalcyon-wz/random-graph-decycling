
# -*- coding: utf-8 -*-
# r1578a_cyclic.py : test R1577-A' : the "cyclic part" of S(x,y) vanishes identically?
# S = S_both (colorings with A,B both forests) + S_cyc (at least one has a cycle)
import random
import sympy as sp

def labels(n,edges,mask,ret_beta=False):
    par=list(range(n)); beta=0
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv:
                beta+=1; continue
            par[ru]=rv
    mp={}; nxt=0; lab=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    if ret_beta: return lab,beta
    return lab

TOP=(0,0,0); T1=(0,0,1); T2=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
def tpart(lab):
    a,b,c=lab[0],lab[1],lab[2]
    if a==b==c: return TOP
    if a==b: return T1
    if a==c: return T2
    if b==c: return PA
    return BOT
SGN={(BOT,TOP):1,(PA,T1):-1,(PA,T2):-1,(T1,T2):-1}

x,y=sp.symbols('x y')
def Ssplit(n,edges):
    m=len(edges); Sb={}; Sc={}
    full=(1<<m)-1
    for mask in range(1<<m):
        la,ba=labels(n,edges,mask,True)
        lb,bb=labels(n,edges,full-mask,True)
        s=SGN.get((tpart(la),tpart(lb)),0)
        if s==0: continue
        key=(len(set(la)),len(set(lb)))
        tgt = Sb if (ba==0 and bb==0) else Sc
        tgt[key]=tgt.get(key,0)+s
    def poly(d):
        return sp.expand(sum(c*x**a*y**b for (a,b),c in d.items() if c))
    return Sb, poly(Sb), Sc, poly(Sc)

print('=== test: cyclic part vanishes? ===')
rng=random.Random(2026)
tests=[]
# n=4,5,6 with various m
for n in [4,5,6]:
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    for m in range(3, min(len(allE),2*n)+1):
        for t in range(3):
            E=sorted(rng.sample(allE,m))
            tests.append((n,E,m))
bad=0; nonzero_both=0; tot=0
for n,E,m in tests:
    Sb,pb,Sc,pc=Ssplit(n,E)
    tot+=1
    if pc!=0:
        bad+=1
        print('  CYCLIC NONZERO: n=%d m=%d E=%s  S_cyc=%s  S_both=%s'%(n,m,E,pc,pb))
    if pb!=0: nonzero_both+=1
print('tests=%d  cyclic_nonzero=%d  both_nonzero=%d'%(tot,bad,nonzero_both))

print()
print('=== shape of both-forest part S_both for n=5 all m (2 samples each) ===')
n=5
allE=[(i,j) for i in range(n) for j in range(i+1,n)]
for m in range(3,11):
    outs=[]
    for t in range(4):
        E=sorted(rng.sample(allE,m))
        Sb,pb,Sc,pc=Ssplit(n,E)
        outs.append((E,pb))
    print('m=%d (2n-m=%d):'%(m,2*n-m))
    for E,pb in outs:
        if pb!=0:
            print('   S_both=%s   factor=%s'%(pb,sp.factor(pb)))
    if all(pb==0 for _,pb in outs):
        print('   all zero')

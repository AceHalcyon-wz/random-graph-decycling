# -*- coding: utf-8 -*-
import random
from collections import Counter

class DSU:
    def __init__(s,n): s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x:
            s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def u(s,a,b):
        a=s.f(a); b=s.f(b)
        if a!=b: s.p[a]=b; return True
        return False

def lab_of(n,edges,mask):
    d=DSU(n); ok=True
    for k,(x,y) in enumerate(edges):
        if mask>>k&1:
            if not d.u(x,y): ok=False
    roots={}; lab=[]
    for v in range(n):
        r=d.f(v)
        if r not in roots: roots[r]=len(roots)
        lab.append(roots[r])
    return ok,lab,len(roots)

def blocks(p):
    d={}
    for i,x in enumerate(p): d.setdefault(x,[]).append(i)
    return frozenset(frozenset(v) for v in d.values())

def tp(p):
    g,a,b=p[0],p[1],p[2]
    if g==a==b: return 'I'
    if g==a: return 'T1'
    if g==b: return 'T2'
    if a==b: return 'P'
    return 'S'

def connected(n,edges):
    d=DSU(n)
    for (x,y) in edges: d.u(x,y)
    r=d.f(0)
    return all(d.f(v)==r for v in range(n))

def colorings(n,edges,terms):
    m=len(edges); full=(1<<m)-1; idx={}
    for mask in range(1<<m):
        okA,labA,cA=lab_of(n,edges,mask)
        if not okA: continue
        okB,labB,cB=lab_of(n,edges,full^mask)
        if not okB: continue
        if cA+cB!=4: continue
        pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
        idx[mask]=(full^mask,pa,pb,cA,cB)
    return idx

def analyze(n,edges,terms,verbose=True):
    m=len(edges)
    idx=colorings(n,edges,terms)
    L=[];R=[]
    for mask,(comp,pa,pb,cA,cB) in idx.items():
        ta,tb=tp(pa),tp(pb)
        if (ta,tb)==('S','I'): L.append(mask)
        elif (ta,tb) in (('P','T1'),('P','T2'),('T1','T2')): R.append(mask)
    Rset=set(R); Lset=set(L)
    def moves(mask):
        res=[]
        for e in range(m):
            nm = mask^(1<<e)
            if nm in idx: res.append(nm)
        return res
    def reach3(s):
        cur={s}
        for _ in range(3):
            nxt=set()
            for x in cur:
                for y in moves(x): nxt.add(y)
            cur=nxt
        return cur
    degL=Counter(); degR=Counter()
    for s in L: degL[len(reach3(s)&Rset)]+=1
    for s in R: degR[len(reach3(s)&Lset)]+=1
    if verbose:
        print("n=%d m=%d |L|=%d |R|=%d  Delta=%d   SUM3_L=%d SUM3_R=%d"%(
            n,m,len(L),len(R),len(L)-len(R)//2,
            sum(k*v for k,v in degL.items()), sum(k*v for k,v in degR.items())))
        print("   deg3(L->R):", dict(sorted(degL.items())))
        print("   deg3(R->L):", dict(sorted(degR.items())))
    return len(L),len(R),degL,degR

# deterministic cases
tests=[(7,[(3,4),(0,4),(3,5),(1,5),(3,6),(2,6),(0,3),(1,6),(2,4),(4,5)]),
       (6,[(0,1),(0,2),(0,3),(0,4),(0,5),(2,3),(2,4),(2,5)]),
       (6,[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5),(2,5),(0,4)]),
       (5,[(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]),
       (5,[(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(1,4)])]
# random connected
random.seed(7)
cnt=0
while cnt<8:
    n=random.choice([6,7,8])
    m=2*n-4
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allp)
    E=allp[:m]
    if not connected(n,E): continue
    tests.append((n,E)); cnt+=1

for t in tests:
    n=t[0]; E=t[1]; terms=(0,1,2)
    try:
        analyze(n,E,terms)
    except Exception as ex:
        print("ERR",n,repr(ex))

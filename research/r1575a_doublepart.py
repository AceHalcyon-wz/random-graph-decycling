
# -*- coding: utf-8 -*-
from fractions import Fraction as F
import random
def partitions_of(n):
    res=[]
    def rec(i,cur,mx):
        if i==n:
            res.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1)
    return res
def ccount(n,edges,subset):
    p=list(range(n))
    def f(x):
        while p[x]!=x:
            p[x]=p[p[x]]; x=p[x]
        return x
    for k,(u,v) in enumerate(edges):
        if subset>>k&1:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
    return len({f(i) for i in range(n)})
def fall(x,k):
    r=F(1)
    for i in range(k): r*=(x-i)
    return r
def check(n,edges,x,y):
    m=len(edges); full=(1<<m)-1
    lhs=F(0)
    for mask in range(1<<m):
        lhs+= (x**ccount(n,edges,mask)) * (y**ccount(n,edges,full^mask))
    P=partitions_of(n)
    Epi=[]
    for pi in P:
        s=set()
        for k,(u,v) in enumerate(edges):
            if pi[u]==pi[v]: s.add(k)
        Epi.append(s)
    rhs=F(0)
    for i,pi in enumerate(P):
        for j,sg in enumerate(P):
            outside=set(range(m))-Epi[j]
            if not outside <= Epi[i]: continue
            rhs+= fall(x,len(set(pi)))*fall(y,len(set(sg)))*(2**len(Epi[i]&Epi[j]))
    return lhs,rhs
random.seed(11)
allpairs=[(i,j) for i in range(5) for j in range(i+1,5)]
tests=0; fail=0
for trial in range(6):
    E=random.sample(allpairs, random.choice([5,6,7]))
    for (x,y) in [(F(3),F(2)),(F(5,2),F(7,3)),(F(1),F(4)),(F(0),F(3))]:
        lhs,rhs=check(5,E,x,y); tests+=1
        if lhs!=rhs: fail+=1; print('FAIL',E,x,y,lhs,rhs)
E6=[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5),(1,5)]
lhs,rhs=check(6,E6,F(3),F(2)); tests+=1
if lhs!=rhs: fail+=1; print('FAIL n=6',lhs,rhs)
print('tests',tests,'fail',fail)

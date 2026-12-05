# -*- coding: utf-8 -*-
import random, itertools
from fractions import Fraction

def parts_of(k):
    def gen(i,mx,cur):
        if i==k:
            yield tuple(cur); return
        for b in range(mx+2):
            cur.append(b); yield from gen(i+1,max(mx,b),cur); cur.pop()
    return sorted(set(gen(0,-1,[])))

class DSU:
    def __init__(s,n): s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x: s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def u(s,a,b):
        a=s.f(a); b=s.f(b)
        if a!=b: s.p[a]=b
    def same(s,a,b): return s.f(a)==s.f(b)

def canon(vec):
    ids={}; out=[]
    for x in vec:
        if x not in ids: ids[x]=len(ids)
        out.append(ids[x])
    return tuple(out)

def typecounts(n,edges,terms):
    PARTS=parts_of(len(terms)); P=len(PARTS); IDX={p:i for i,p in enumerate(PARTS)}
    m=len(edges); M={}
    for mask in range(1<<m):
        comp=(1<<m)-1-mask
        ok=True
        for sel in (mask,comp):
            d=DSU(n); good=True
            for e,(x,y) in enumerate(edges):
                if sel>>e&1:
                    if d.same(x,y): good=False; break
                    d.u(x,y)
            if not good: ok=False; break
        if not ok: continue
        d=DSU(n)
        for e,(x,y) in enumerate(edges):
            if mask>>e&1: d.u(x,y)
        lab={}; out=[]
        for t in terms:
            r=d.f(t)
            if r not in lab: lab[r]=len(lab)
            out.append(lab[r])
        pa=canon(out)
        d=DSU(n)
        for e,(x,y) in enumerate(edges):
            if comp>>e&1: d.u(x,y)
        lab={}; out=[]
        for t in terms:
            r=d.f(t)
            if r not in lab: lab[r]=len(lab)
            out.append(lab[r])
        pb=canon(out)
        i,j=IDX[pa],IDX[pb]
        if i>j: i,j=j,i
        M[(i,j)]=M.get((i,j),0)+1
    return M,PARTS

def analyze(M,PARTS):
    k=len(PARTS[0]); P=len(PARTS)
    TOP=[i for i,p in enumerate(PARTS) if len(set(p))==1][0]
    T3=[i for i,p in enumerate(PARTS) if len(set(p))==3]
    B2=[i for i,p in enumerate(PARTS) if len(set(p))==2]
    lhs=0
    for t in T3:
        a,b=min(TOP,t),max(TOP,t); lhs+=M.get((a,b),0)
    rhs=0
    for x in range(len(B2)):
        for y in range(x+1,len(B2)):
            a,b=min(B2[x],B2[y]),max(B2[x],B2[y]); rhs+=M.get((a,b),0)
    return lhs,rhs,T3,B2

def rand_graph(rng,n,m):
    edges=set()
    for v in range(1,n):
        edges.add((min(v,rng.randrange(v)),max(v,rng.randrange(v))))
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    for e in allp:
        if len(edges)>=m: break
        edges.add(e)
    return sorted(edges)

rng=random.Random(20261027)
for k,n,m in [(3,6,8),(4,6,8),(5,6,8),(5,7,10),(6,7,10)]:
    terms=tuple(range(k))
    for t in range(3):
        E=rand_graph(rng,n,m)
        M,PARTS=typecounts(n,E,terms)
        lhs,rhs,T3,B2=analyze(M,PARTS)
        print('k=%d n=%d m=%d trial=%d  LHS(TOP,3blk)=%d  RHS(2blk pairs)=%d  diff=%d  #T3=%d #B2=%d'%(k,n,m,t,lhs,rhs,lhs-rhs,len(T3),len(B2)))

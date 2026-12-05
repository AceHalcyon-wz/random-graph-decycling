# -*- coding: utf-8 -*-
import random, itertools
from fractions import Fraction

def det_bareiss(M):
    n=len(M)
    if n==0: return 1
    A=[[Fraction(x) for x in row] for row in M]
    sign=1; prev=Fraction(1)
    for k in range(n-1):
        if A[k][k]==0:
            piv=None
            for i in range(k+1,n):
                if A[i][k]!=0: piv=i; break
            if piv is None: return 0
            A[k],A[piv]=A[piv],A[k]; sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n):
                A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])/prev
            A[i][k]=0
        prev=A[k][k]
    return sign*A[n-1][n-1]

def lap(n,edges):
    L=[[0]*n for _ in range(n)]
    for x,y in edges:
        L[x][x]+=1; L[y][y]+=1; L[x][y]-=1; L[y][x]-=1
    return L

def minor(L, keep):
    return [[L[i][j] for j in keep] for i in keep]

class DSU:
    def __init__(s,n): s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x: s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def u(s,a,b):
        a=s.f(a); b=s.f(b)
        if a!=b: s.p[a]=b; return True
        return False

def comps(n,edges,sel):
    d=DSU(n); ok=True
    for k,(x,y) in enumerate(edges):
        if sel>>k&1:
            if not d.u(x,y): ok=False
    roots={}
    lab=[]
    for v in range(n):
        r=d.f(v)
        if r not in roots: roots[r]=len(roots)
        lab.append(roots[r])
    return ok,lab,len(roots)

def analyze(n,edges,terms):
    m=len(edges); full=(1<<m)-1
    L=0; R=0; D2=0
    tk=len(terms)
    # spanning trees
    for mask in range(1<<m):
        ok,labA,cA=comps(n,edges,mask)
        if not ok: continue
        comp=full^mask
        okB,labB,cB=comps(n,edges,comp)
        if not okB: continue
        if cA+cB!=4: continue
        # terminal partitions
        pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
        bA=len(set(pa)); bB=len(set(pb))
        if bA==1 and bB==tk and cA==1 and cB==tk:
            L+=1
        elif bA==2 and bB==2 and cA==2 and cB==2:
            # distinct partitions?
            # normalize partitions: frozenset of frozensets
            def blocks(p):
                d={}
                for i,x in enumerate(p): d.setdefault(x,[]).append(i)
                return frozenset(frozenset(v) for v in d.values())
            if blocks(pa)!=blocks(pb): R+=1
            else: D2+=1
    return L,R,D2

def rand_graph(rng,n,m):
    edges=set()
    for v in range(1,n):
        u=rng.randrange(v); edges.add((min(u,v),max(u,v)))
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    for e in allp:
        if len(edges)>=m: break
        edges.add(e)
    return sorted(edges)

rng=random.Random(777001)
print("n, m, L, R, D2, detL[V\\terms], detL[pairminor], Delta")
for trial in range(12):
    n=6; m=8
    E=rand_graph(rng,n,m); terms=(0,1,2)
    Lv,Rv,D2v=analyze(n,E,terms)
    Lm=lap(n,E)
    keep=[v for v in range(n) if v not in terms]
    d1=det_bareiss(minor(Lm,keep))
    # some other minors
    d2=det_bareiss(minor(Lm,[2,3,4,5]))
    d3=det_bareiss(minor(Lm,[0,1,2,3]))
    print(n,m,Lv,Rv,D2v,d1,d2,d3, Lv-Rv, "E=",E)

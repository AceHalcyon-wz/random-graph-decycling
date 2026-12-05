# -*- coding: utf-8 -*-
import itertools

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

def analyze(n,edges,terms):
    m=len(edges); full=(1<<m)-1
    L=[];R=[]
    for mask in range(1<<m):
        okA,labA,cA=comps(n,edges,mask)
        if not okA: continue
        comp=full^mask
        okB,labB,cB=comps(n,edges,comp)
        if not okB: continue
        if cA+cB!=4: continue
        pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
        bA=len(set(pa)); bB=len(set(pb))
        if bA==1 and bB==3 and cA==1 and cB==3:
            L.append((mask,comp))
        elif bA==2 and bB==2 and blocks(pa)!=blocks(pb):
            R.append((mask,comp))
    return L,R

def estr(edges,mask):
    return [edges[i] for i in range(len(edges)) if mask>>i&1]

n=6
E=[(0,1),(0,2),(0,3),(0,4),(0,5),(2,3),(2,4),(2,5)]
terms=(0,1,2)
L,R=analyze(n,E,terms)
print("L count",len(L),"R count",len(R))
for i,(mask,comp) in enumerate(L):
    okA,labA,cA=comps(n,E,mask); okB,labB,cB=comps(n,E,comp)
    print("L%d A=%s | B=%s  compsB=%s"%(i,estr(E,mask),estr(E,comp),[labB[v] for v in range(n)]))
print()
for i,(mask,comp) in enumerate(R):
    okA,labA,cA=comps(n,E,mask); okB,labB,cB=comps(n,E,comp)
    print("R%d A=%s | B=%s  partA=%s partB=%s"%(i,estr(E,mask),estr(E,comp),[labA[t] for t in terms],[labB[t] for t in terms]))

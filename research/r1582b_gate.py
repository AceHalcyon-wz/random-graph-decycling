
# -*- coding: utf-8 -*-
# R1582: ordered sgn convention; gates n=4/n=5 all graphs; pair-sum test for d=2,3,4
import itertools, random

def labels(n, edges, mask):
    par=list(range(n))
    def f(a):
        while par[a]!=a:
            par[a]=par[par[a]]; a=par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            a,b=f(u),f(v)
            if a!=b: par[a]=b
    mp={}; out=[]
    for i in range(n):
        r=f(i)
        if r not in mp: mp[r]=len(mp)
        out.append(mp[r])
    return tuple(out), len(mp)

def sgn_ord(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if tA==(0,1,1) and tB in ((0,0,1),(0,1,0)): return -1
    if tA==(0,1,1) and tB==(0,0,1): return -1
    if tA==(0,1,1) and tB==(0,1,0): return -1
    return 0

def Sboth(n, edges, terms=(0,1,2)):
    m=len(edges); full=(1<<m)-1; res={}
    for mask in range(1<<m):
        labA,cA=labels(n,edges,mask)
        if cA!=n-bin(mask).count('1'): continue
        labB,cB=labels(n,edges,full^mask)
        if cB!=n-bin(full^mask).count('1'): continue
        t=sgn_ord(tuple(labA[x] for x in terms), tuple(labB[x] for x in terms))
        if t: res[(cA,cB)]=res.get((cA,cB),0)+t
    return res

def uv(res): return res.get((3,1),0), res.get((2,2),0)
def Delta(res): u,v=uv(res); return u+v

# GATE A: n=4, m=4, all graphs
bad=0; tested=0
for E in itertools.combinations([(i,j) for i in range(4) for j in range(i+1,4)],4):
    tested+=1
    if Delta(Sboth(4,list(E)))!=0: bad+=1
print('GATE n=4 m=4 tested',tested,'nonzero Delta',bad)
# GATE B: n=5, m=6 all graphs
allE5=[(i,j) for i in range(5) for j in range(i+1,5)]
bad=0; tested=0
for E in itertools.combinations(allE5,6):
    tested+=1
    if Delta(Sboth(5,list(E)))!=0: bad+=1
print('GATE n=5 m=6 tested',tested,'nonzero Delta',bad)

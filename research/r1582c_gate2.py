
# -*- coding: utf-8 -*-
import itertools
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
# terminals (g,a,b)=(0,1,2); I=(0,0,0); T1={g,a}=(0,0,1); T2={g,b}=(0,1,0); P={a,b}=(0,1,1); S=(0,1,2)
def sgn_ord(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if (tA,tB) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
    return 0
def sgn_sym(tA,tB):
    s=sgn_ord(tA,tB)
    if s: return s
    if (tB,tA) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
    return 0
def Sboth(n, edges, terms=(0,1,2), SGN=sgn_ord):
    m=len(edges); full=(1<<m)-1; res={}
    for mask in range(1<<m):
        labA,cA=labels(n,edges,mask)
        if cA!=n-bin(mask).count('1'): continue
        labB,cB=labels(n,edges,full^mask)
        if cB!=n-bin(full^mask).count('1'): continue
        t=SGN(tuple(labA[x] for x in terms), tuple(labB[x] for x in terms))
        if t: res[(cA,cB)]=res.get((cA,cB),0)+t
    return res
def Delta(res): return res.get((3,1),0)+res.get((2,2),0)
for SGN,name in ((sgn_ord,'ordered'),(sgn_sym,'symmetric')):
    allE4=[(i,j) for i in range(4) for j in range(i+1,4)]
    bad=sum(1 for E in itertools.combinations(allE4,4) if Delta(Sboth(4,list(E),SGN=SGN))!=0)
    allE5=[(i,j) for i in range(5) for j in range(i+1,5)]
    bad5=sum(1 for E in itertools.combinations(allE5,6) if Delta(Sboth(5,list(E),SGN=SGN))!=0)
    print(name,'n=4 nonzero',bad,'/15 ; n=5 nonzero',bad5,'/210')
# also print shape data for the 15 n=4 graphs under ordered
for E in itertools.combinations([(i,j) for i in range(4) for j in range(i+1,4)],4):
    r=Sboth(4,list(E))
    print('E',E,'u,v=',r.get((3,1),0),r.get((2,2),0),'Delta',Delta(r))

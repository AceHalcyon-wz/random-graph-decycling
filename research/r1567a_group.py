# -*- coding: utf-8 -*-
"""R1567-A 试验：边界 m=2n-4 的 SI vs NEG 计数平衡是否按"更细的结构量"分组成立。
分组候选：
  G1: A 的块大小多重集 (S节点 3 块; 负类 2 块)
  G2: kA = A-bars 的 B 边跨块数（S 节点 A 3 块; 负类 A 2 块）
  G3: (c(A), kA)
若某分组下逐组平衡，则说明存在更细的局部恒等式。"""
import sys
from collections import Counter, defaultdict
sys.path.insert(0,'research')
def dsu(n,edges,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            a,b=f(u),f(v)
            if a!=b: par[a]=b
    return [f(i) for i in range(n)]
def forest(n,edges,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            a,b=f(u),f(v)
            if a==b: return False
            par[a]=b
    return True
def typ(n,edges,mask):
    p=dsu(n,edges,mask)
    if p[0]==p[1]==p[2]: return 'I'
    if p[0]==p[1]: return 'T1'
    if p[0]==p[2]: return 'T2'
    if p[1]==p[2]: return 'P'
    return 'S'
def blocks_info(n,edges,mask_A,mask_B):
    p=dsu(n,edges,mask_A)
    # blocks of A
    blk={}
    for v in range(n): blk.setdefault(p[v],[]).append(v)
    sizes=sorted(len(v) for v in blk.values())
    rootof={}
    for r,vs in blk.items():
        for v in vs: rootof[v]=r
    kA=0
    for i,(u,v) in enumerate(edges):
        if mask_B>>i&1 and rootof[u]!=rootof[v]: kA+=1
    return tuple(sizes), kA, len(blk)
def analyze(n,E):
    m=len(E); full=(1<<m)-1
    g1=defaultdict(lambda:[0,0]); g2=defaultdict(lambda:[0,0]); g3=defaultdict(lambda:[0,0])
    cS=cN=0
    for A in range(full+1):
        B=full^A
        if not forest(n,E,A) or not forest(n,E,B): continue
        ta,tb=typ(n,E,A),typ(n,E,B)
        if (ta,tb)==('S','I'):
            cS+=1
            sz,kA,nb=blocks_info(n,E,A,B)
            g1[sz][0]+=1; g2[(nb,kA)][0]+=1; g3[(nb,kA)][0]+=1
        elif (ta,tb) in {('P','T1'),('P','T2'),('T1','T2')}:
            cN+=1
            sz,kA,nb=blocks_info(n,E,A,B)
            g1[sz][1]+=1; g2[(nb,kA)][1]+=1; g3[(nb,kA)][1]+=1
    return cS,cN,g1,g2
import random
rng=random.Random(5)
def boundary(n):
    m=2*n-4
    cand=[(i,j) for i in range(n) for j in range(i+1,n) if not (i<3 and j<3)]
    while True:
        E=[tuple(sorted(e)) for e in rng.sample(cand,m)]
        p=list(range(n))
        def f(x):
            while p[x]!=x: p[x]=p[p[x]]; x=p[x]
            return x
        for u,v in E:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
        if len({f(i) for i in range(n)})==1: return E
tot_bad1=tot_bad2=0
for n in (5,6):
    for tr in range(6):
        E=boundary(n)
        cS,cN,g1,g2=analyze(n,E)
        bad1=[k for k,(a,b) in g1.items() if a!=b]
        bad2=[k for k,(a,b) in g2.items() if a!=b]
        tot_bad1+=len(bad1); tot_bad2+=len(bad2)
        print("n=%d m=%d cS=%d cN=%d  G1_unbal=%d G2_unbal=%d"%(n,len(E),cS,cN,len(bad1),len(bad2)))
        if bad1[:3]: print("   G1 bad groups:",[(k,g1[k]) for k in bad1[:3]])
        if bad2[:3]: print("   G2 bad groups:",[(k,g2[k]) for k in bad2[:3]])
print("TOTAL unbalanced groups: G1=%d G2=%d"%(tot_bad1,tot_bad2))


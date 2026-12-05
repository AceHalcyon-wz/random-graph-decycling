# -*- coding: utf-8 -*-
import random, itertools, math
rng=random.Random(11)
n,d=6,4
def sample():
    stubs=[v for v in range(n) for _ in range(d)]
    rng.shuffle(stubs)
    A=[[0]*n for _ in range(n)]
    for i in range(0,len(stubs),2):
        u,v=stubs[i],stubs[i+1]
        if u==v: A[u][u]+=2
        else: A[u][v]+=1; A[v][u]+=1
    return A
G=400000
hit4=0; hitB=0; hitBoth=0
for _ in range(G):
    A=sample()
    T=[0,1,2,3]; Bv=[4,5]
    edges=[(0,1),(1,2),(2,3),(0,3)]
    ok=True
    # exactly the 4-cycle on T
    for u in T:
        for v in T:
            if u<v:
                want=1 if (u,v) in edges else 0
                if A[u][v]!=want: ok=False
    indepB = (A[4][5]==0)
    if ok and indepB: hitBoth+=1
    if ok: hit4+=1
    if indepB: hitB+=1
print('P(fixed 4-cycle induced, B={4,5} indep)=%.6e  (formula 2.646e-3)'%(hitBoth/G))
print('P(fixed 4-cycle induced)=%.6e  P(B indep)=%.6f'%(hit4/G,hitB/G))

# -*- coding: utf-8 -*-
import random
rng=random.Random(3)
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
G=200000
h1=0;h2=0;h4=0
for _ in range(G):
    A=sample()
    if A[0][1]>0: h1+=1
    if A[0][1]>0 and A[1][2]>0: h2+=1
    if all(A[u][v]>0 for u,v in [(0,1),(1,2),(2,3),(0,3)]): h4+=1
print('P(01)=%.4f  P(01,12)=%.4f  P(4-cycle edges)=%.5f'%(h1/G,h2/G,h4/G))
print('theory 16/23=%.4f  192/483=%.4f  20736/156009=%.5f'%(16/23,192/483,20736/156009))

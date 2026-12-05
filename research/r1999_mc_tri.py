# -*- coding: utf-8 -*-
import random
rng=random.Random(5)
n,d,k=6,4,4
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
tri=0; cyc4=0
for _ in range(G):
    A=sample()
    # A-set {0,1,2,3}: exact triangle on {0,1,2}, vertex 3 attached, no other edges in A, B={4,5} indep
    if A[0][1]==1 and A[1][2]==1 and A[0][2]==1 and A[0][3]==0 and A[1][3]==0 and A[2][3]==0 and A[4][5]==0 and A[3][3]==0 and A[0][0]==0 and A[1][1]==0 and A[2][2]==0:
        tri+=1
print('MC P(fixed triangle {012} + detached vertex 3 in A, B indep)=%.6f   formula 0.01587'%(tri/G))

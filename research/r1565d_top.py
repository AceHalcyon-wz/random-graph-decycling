# -*- coding: utf-8 -*-
"""R1565-D: Δ 的顶系数 = x^2 校验 + x=0 情形的下一阶符号。"""
import sys, random
sys.path.insert(0,'research'); sys.setrecursionlimit(200000)
from r1565c_lead import polys
import r1565a_recur as eng
from r1565a_recur import PARTS, idx, addp, D1, D2, S5

def top(p):
    for i in range(len(p)-1,-1,-1):
        if p[i]!=0: return i,p[i]
    return None,0

rng=random.Random(31415)
cases=0; xnonzero=0; xzero_nonN=0; fails_top=0; lead_neg=0
for n in range(5,13):
    for tr in range(10):
        m=rng.randint(n, min(2*n-4, n*(n-1)//2-4))
        allE=[(i,j) for i in range(n) for j in range(i+1,n) if not (i<3 and j<3)]
        if m>len(allE): continue
        E=[tuple(sorted(e)) for e in rng.sample(allE,m)]
        N,R,Xp=polys(n,E)
        Z=eng.vec_of(n,E)
        x=top(Xp)[1]
        dN,cN=top(N)
        if dN is None: continue
        cases+=1
        if x!=0:
            xnonzero+=1
            if dN!=2*n-4 or cN!=x*x: fails_top+=1
        else:
            if cN<0: lead_neg+=1
            else: xzero_nonN+=1
print("cases=%d x!=0:%d (top=x^2 fails %d) ; x==0 & N!=0: %d ; leading negative: %d"%(
  cases,xnonzero,fails_top,xzero_nonN,lead_neg))


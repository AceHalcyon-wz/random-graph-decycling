# -*- coding: utf-8 -*-
"""R1565-C: Δ(=N) 的 1/t 展开：最高非零系数符号普查（大 t 正性路线）。"""
import sys, random, json, time
sys.path.insert(0,'research'); sys.setrecursionlimit(200000)
import r1565a_recur as eng
from r1565a_recur import PARTS, idx, addp, D1, D2, S5

def polys(n,E):
    v=eng.vec_of(n,E)
    def ssum(ps):
        r=[0]
        for p in ps: r=addp(r,list(v[idx[p]]))
        return r
    Z=ssum(PARTS)
    X1=ssum([p for p in PARTS if p[0]!=p[1]]); X2=ssum([p for p in PARTS if p[2]!=p[3]])
    BAD=ssum(list(S5)); d1=list(v[idx[D1]]); d2=list(v[idx[D2]]); Xp=addp(d1,d2,-1)
    def pmul(a,b):
        out=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y: out[i+j]+=x*y
        return out
    N=addp(pmul(X1,X2),pmul(Z,BAD),-1)
    R=addp(N,pmul(Xp,Xp),-1)
    return N,R,Xp

def top_sign(p):
    for i in range(len(p)-1,-1,-1):
        if p[i]!=0: return i, (1 if p[i]>0 else -1 if p[i]<0 else 0), p[i]
    return None,0,0

rng=random.Random(777)
fam=[]
# 环族
for n in range(4,13):
    fam.append(('C%d'%n, [(i,(i+1)%n) if i<(i+1)%n else ((i+1)%n,i) for i in range(n)]))
# 完全图
for n in (4,5,6):
    fam.append(('K%d'%n, [(i,j) for i in range(n) for j in range(i+1,n)]))
# 随机硬核 + 稀疏
for n in range(5,13):
    for tr in range(12):
        m=rng.randint(n, min(2*n-4, n*(n-1)//2-4))
        allE=[(i,j) for i in range(n) for j in range(i+1,n) if not (i<3 and j<3)]
        if m>len(allE): continue
        fam.append(('rand_n%d_%d'%(n,tr), rng.sample(allE,m)))
bad=[]; stats={}
for name,E in fam:
    n=max(max(e) for e in E)+1
    E=[tuple(sorted(e)) for e in E]
    N,R,Xp=polys(n,E)
    dN,sN,vN=top_sign(N); dR,sR,vR=top_sign(R)
    key=(sN,sR); stats[key]=stats.get(key,0)+1
    if sN is not None and sN<0: bad.append((name,n,len(E),dN,vN))
print("cases",len(fam),"top-sign(N,R) histogram",stats)
print("BAD (leading N negative):",bad[:10])


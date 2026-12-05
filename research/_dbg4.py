# -*- coding: utf-8 -*-
import sys, random
sys.stdout.reconfigure(encoding='utf-8')
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
def same(p,i,j): return p[i]==p[j]
D1=(0,1,0,1); D2=(0,1,1,0)
NOTX=[p for p in PARTS if not same(p,0,1)]
NOTY=[p for p in PARTS if not same(p,2,3)]
S5=[p for p in PARTS if (not same(p,0,1)) and (not same(p,2,3)) and p not in (D1,D2)]
IDX={p:i for i,p in enumerate(PARTS)}
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def addp(x,y,s=1):
    n=max(len(x),len(y)); return trim([(x[i] if i<len(x) else 0)+s*(y[i] if i<len(y) else 0) for i in range(n)])
def pmul(a,b):
    if not a or not b: return []
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: out[i+j]+=x*y
    return trim(out)
def Q(v):
    sx=[0]; sy=[0]; sa=[0]; sb=[0]
    for i,p in enumerate(PARTS):
        if p in NOTX: sx=addp(sx,v[i])
        if p in NOTY: sy=addp(sy,v[i])
        sa=addp(sa,v[i])
        if p in S5: sb=addp(sb,v[i])
    q=addp(pmul(sx,sy), pmul(sa,sb), -1)
    x=addp(v[IDX[D1]],v[IDX[D2]],-1)
    return addp(q,pmul(x,x),-1)
random.seed(3)
def rv(): return [trim([random.randint(0,3) for _ in range(random.randint(0,4))]) for _ in range(15)]
bad=0
for _ in range(50):
    u=rv(); w=rv()
    d=addp(addp(Q([addp(u[i],w[i]) for i in range(15)]),Q(u),-1),Q(w),-1)
    if any(c%2 for c in d):
        bad+=1
        if bad<3:
            print("ODD",d)
print("parity failures:",bad,"/50")
# 检查 Q 的二次齐性
u=rv()
q2=Q([[2*c for c in p] for p in u]); q1=Q(u)
print("Q(2u)-4Q(u) =",addp(q2,[[4*c for c in p] for p in q1] if False else [4*c for c in q1],-1))

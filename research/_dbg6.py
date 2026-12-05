# -*- coding: utf-8 -*-
import sys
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
def Q(v, dbg=False):
    sx=[0]; sy=[0]; sa=[0]; sb=[0]
    for i,p in enumerate(PARTS):
        if p in NOTX: sx=addp(sx,v[i])
        if p in NOTY: sy=addp(sy,v[i])
        sa=addp(sa,v[i])
        if p in S5: sb=addp(sb,v[i])
    q=addp(pmul(sx,sy), pmul(sa,sb), -1)
    x=addp(v[IDX[D1]], v[IDX[D2]], -1)
    if dbg: print(" sx",sx," sy",sy," sa",sa," sb",sb," q",q," x",x)
    return addp(q,pmul(x,x),-1)
u=[[0] for _ in range(15)]; u[8]=[1]
w=[[0] for _ in range(15)]; w[12]=[1]
print("Q(u8)=",Q(u,True))
print("Q(u12)=",Q(w,True))
z=[addp(u[i],w[i]) for i in range(15)]
print("Q(u8+u12)=",Q(z,True))

# -*- coding: utf-8 -*-
import importlib.util, os, sys
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
def same(p,i,j): return p[i]==p[j]
IDX={p:i for i,p in enumerate(PARTS)}
D1=(0,1,0,1); D2=(0,1,1,0)
NOTX=[p for p in PARTS if not same(p,0,1)]
NOTY=[p for p in PARTS if not same(p,2,3)]
S5=[p for p in PARTS if (not same(p,0,1)) and (not same(p,2,3)) and p not in (D1,D2)]
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def addv(x,y,s=1):
    n=max(len(x),len(y)); return trim([(x[i] if i<len(x) else 0)+s*(y[i] if i<len(y) else 0) for i in range(n)])
def pmul(a,b):
    if not a or not b: return []
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: out[i+j]+=x*y
    return trim(out)
def vec(n,E,terms=TERMS):
    d=rr.partition_polys(n,list(E),terms)
    return [trim(d.get(p,[0])) for p in PARTS]
def Q(v):
    sx=[0]; sy=[0]; sa=[0]; sb=[0]
    for i,p in enumerate(PARTS):
        pi=v[i]
        if p in NOTX: sx=addv(sx,pi)
        if p in NOTY: sy=addv(sy,pi)
        sa=addv(sa,pi)
        if p in S5: sb=addv(sb,pi)
    q=addv(pmul(sx,sy), pmul(sa,sb), -1)
    x=addv(v[IDX[D1]],v[IDX[D2]],-1)
    return addv(q,pmul(x,x),-1)
E=[(0,4),(3,5),(2,5),(2,3),(2,4),(4,5),(1,4),(0,1),(0,3),(1,3)]
n=6
print("Q==R:", Q(vec(n,E))==trim(rr.N_X_R(n,E,TERMS)[2]))
e=(0,4)
n1,E1,_=rr.remove(n,list(E),e)
n2,E2,t2=rr.contract(n,list(E),e,TERMS)
print("remove:",n1,E1)
print("contract:",n2,E2,"terms",t2)
x=vec(n1,E1); y=vec(n2,E2)
print("x slots nonzero:",[(PARTS[i],x[i]) for i in range(15) if x[i]])
print("y slots nonzero:",[(PARTS[i],y[i]) for i in range(15) if y[i]])
print("Q(x)",Q(x),"R1",trim(rr.N_X_R(n1,E1,TERMS)[2]))
print("Q(y)",Q(y),"R2",trim(rr.N_X_R(n2,E2,t2)[2]), "R2_terms0123", trim(rr.N_X_R(n2,E2,TERMS)[2]))

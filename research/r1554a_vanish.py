# -*- coding: utf-8 -*-
import os, random, importlib.util, json, itertools
from fractions import Fraction
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
D1=(0,1,0,1); D2=(0,1,1,0)
S5=[p for p in PARTS if p[0]!=p[1] and p[2]!=p[3] and p not in (D1,D2)]
def c(p,k):
    p=rr.trim(p) if p else [0]
    return p[k] if k<len(p) else 0
def conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E: par[f(a)]=f(b)
    return len({f(0),f(1),f(2),f(3)})==1
def poly(n,E,terms=T4):
    return rr.N_X_R(n,E,terms)
# ---- part 1: coefficient vanishing probes
res={'n':{},'vanish':{}}
for n in (5,6,7,8):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    graphs=[]
    if n==5:
        for mask in range(1,1<<len(pairs)):
            E=[pairs[k] for k in range(len(pairs)) if mask>>k&1]
            if conn(n,E): graphs.append(E)
    else:
        random.seed(100+n)
        pr=pairs
        while len(graphs)<80:
            m=random.randint(n,min(len(pr),n+3))
            E=sorted(random.sample(pr,m))
            if conn(n,E): graphs.append(E)
    v4=0; v5=0; v6=0; tot=0; bad4=[]
    for E in graphs:
        N,X,R=poly(n,E)
        tot+=1
        if c(R,2*n-4)!=0: v4+=1
        if c(R,2*n-6)!=0: v6+=1
    res['n'][n]=dict(total=tot,top4_nonzero=v4,top6_nonzero=v6)
    print('n',n,'total',tot,'[t^%d]R nonzero'%(2*n-4),v4,'[t^%d]R nonzero'%(2*n-6),v6)
print(json.dumps(res['n']))


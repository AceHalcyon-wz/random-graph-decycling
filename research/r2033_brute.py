# -*- coding: utf-8 -*-
# r2033_brute.py : n=4,d=3 全配对穷举：E X_pf, E X_pf^2 与结构求和对照
import sys,itertools
from math import factorial
sys.stdout.reconfigure(encoding='utf-8')
n,d=4,3; k=n*d//(2*d-2)
stubs=list(range(n))*d
def comps_ok(edges,Aset):
    par={v:v for v in Aset}
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for (u,v) in edges:
        if u in Aset and v in Aset:
            a=find(u); b=find(v)
            if a!=b: par[b]=a
    ev={}; vv={}
    for v in Aset: vv[find(v)]=0
    for v in Aset: ev[find(v)]=0
    for v in Aset: vv[find(v)]+=1
    for (u,v) in edges:
        if u in Aset and v in Aset:
            ev[find(u)]+=1
    for r in vv:
        if ev[r]!=vv[r]: return False
    return True
subsets=list(itertools.combinations(range(n),k))
cnt=0; tot=0; tot2=0; fixedcnt=None
A0=set(subsets[0])
def rec(rem,edges):
    global cnt,tot,tot2,fixedcnt
    if not rem:
        cnt+=1
        X=0; f=0
        for A in subsets:
            if comps_ok(edges,set(A)): X+=1
        if comps_ok(edges,A0): f=1
        tot+=X; tot2+=X*X
        if fixedcnt is None: fixedcnt=0
        fixedcnt+=f
        return
    u=rem[0]
    for i in range(1,len(rem)):
        v=rem[i]
        rec(rem[1:i]+rem[i+1:],edges+[(u,v)])
rec(stubs,[])
print('pairings',cnt)
print('E X_pf = %.6f'%(tot/cnt))
print('E X_pf^2 = %.6f'%(tot2/cnt))
print('P(fixed A pf) = %.8f  -> expected E X = 4*that = %.6f'%(fixedcnt/cnt,4*fixedcnt/cnt))
print('count pairings with fixed A pf =',fixedcnt,'of',cnt)

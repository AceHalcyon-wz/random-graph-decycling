# -*- coding: utf-8 -*-
import sys
from math import factorial
sys.stdout.reconfigure(encoding='utf-8')
n,d,k=4,3,3
s=3; q=0; t=1
const=factorial(d)**n
pairsP=[(u,v) for u in range(s) for v in range(u,s)]
tot=0.0; rows=[]
def pf_ok(PP,PQ):
    nV=s+q; par=list(range(nV))
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    def uni(a,b):
        a=find(a); b=find(b)
        if a!=b: par[b]=a
    for (u,v) in PP: uni(u,v)
    ev={}; vv={}
    for (u,v),m in PP.items():
        r=find(u); ev[r]=ev.get(r,0)+m
    for x in range(nV):
        r=find(x); vv[r]=vv.get(r,0)+1
    for r in vv:
        if ev.get(r,0)!=vv[r]: return False
    return True
def rec_p(idx,PP,deg):
    global tot
    if idx==len(pairsP):
        if not pf_ok(PP,{}): return
        rem=[d-deg[u] for u in range(s)]
        if any(x<0 for x in rem) or sum(rem)!=d*t: return
        w=const
        for (u,v),m in PP.items():
            if u==v: w/=(2**m)*factorial(m)
            else: w/=factorial(m)
        w*=factorial(d*t)/factorial(d)**t
        for x in rem: w/=factorial(x)
        tot+=w
        rows.append((tuple(sorted(PP.items())),tuple(rem),w))
        return
    u,v=pairsP[idx]
    lim=(d-deg[u])//2 if u==v else min(d-deg[u],d-deg[v])
    for m in range(lim+1):
        if m: PP[(u,v)]=m; deg[u]+=m; deg[v]+=m
        rec_p(idx+1,PP,deg)
        if m: deg[u]-=m; deg[v]-=m; del PP[(u,v)]
rec_p(0,{},[0]*s)
print('structs',len(rows),'W',tot,'W/1296',tot/1296,'true 7290 -> ratio',7290/(tot))
for r in rows: print(r)

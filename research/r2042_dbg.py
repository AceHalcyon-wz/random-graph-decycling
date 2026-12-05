# -*- coding: utf-8 -*-
import sys,itertools
sys.stdout.reconfigure(encoding='utf-8')
n,d=4,3
adj=[0]*n; deg=[0]*n
def rec(u,depth=0):
    print(' '*depth,'u',u,'deg',deg,'adj',adj)
    if u==n:
        yield tuple(adj); return
    need=d-deg[u]
    cand=[v for v in range(u+1,n) if deg[v]<d]
    print(' '*depth,'need',need,'cand',cand)
    if need<0 or need>len(cand): return
    for ch in itertools.combinations(cand,need):
        m=0
        for v in ch: m|=1<<v
        prev=adj[u]
        for v in ch: adj[v]|=1<<u; deg[v]+=1
        adj[u]=prev|m
        s=0; ok=True
        for v in range(u+1,n):
            r=d-deg[v]
            if r<0: ok=False; break
            s+=r
        bnd=2*((n-u-2)*(n-u-1)//2) if (n-u-2)>1 else 0
        print(' '*depth,'ch',ch,'s',s,'bnd',bnd)
        if ok and s%2==0 and s<=bnd:
            yield from rec(u+1,depth+1)
        adj[u]=prev
        for v in ch: adj[v]&=~(1<<u); deg[v]-=1
print('count',len(list(rec(0))))

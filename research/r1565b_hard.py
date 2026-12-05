# -*- coding: utf-8 -*-
"""R1565-B: 硬核族大 n 普查（删-缩递归引擎）。"""
import sys, random, json, time
sys.path.insert(0,'research')
sys.setrecursionlimit(200000)
import r1565a_recur as eng

def trim(p):
    q=list(p)
    while len(q)>1 and q[-1]==0: q.pop()
    return q

def is_conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        a,b=f(u),f(v)
        if a!=b: par[a]=b
    return len({f(i) for i in range(n)})==1

rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 20261023)
out=[]
for n in range(9,15):
    m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n) if not (i<3 and j<3)]
    got=0; tries=0
    t0=time.time()
    while got<15 and tries<4000:
        tries+=1
        E=rng.sample(allE,m)
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if any(deg[t]==0 for t in (0,1,2,3)): continue
        if any(deg[z]<3 for z in range(4,n)): continue
        if not is_conn(n,E): continue
        got+=1
        try:
            R,X,N=eng.R_of(n,E)
            R=trim(R)
            neg=[(i,c) for i,c in enumerate(R) if c<0]
            out.append({'n':n,'m':m,'E':[list(e) for e in E],'deg':len(R)-1,'neg':neg,'cache':len(eng.CACHE)})
        except RecursionError:
            out.append({'n':n,'E':[list(e) for e in E],'err':'recursion'})
    print("n=%d done=%d tries=%d time=%.1fs cache=%d"%(n,got,tries,time.time()-t0,len(eng.CACHE)))
neg=sum(1 for r in out if r.get('neg'))
print("SUMMARY cases=%d negative=%d"%(len(out),neg))
json.dump(out,open('research/r1565b_hardcore.json','w'))


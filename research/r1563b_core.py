# -*- coding: utf-8 -*-
"""R1563-A 扩域门：n=9 (m=14) / n=10 (m=16) 边界图上的剥离恒等式。"""
import sys, random
sys.path.insert(0,'research')
from r1563a_dpath import Delta, pool_noTT, del_vertex
rng=random.Random(77123)
res={}
for n,trials in ((9,25),(10,12)):
    m=2*n-4; tot=0; fails=0; nonzero=0
    for trial in range(trials):
        p=pool_noTT(n); rng.shuffle(p); E=p[:m]
        d0=Delta(n,E,0,1,2)
        if d0!=0: nonzero+=1
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        done=0
        for z in range(3,n):
            if deg[z]!=2 or done>=1: continue
            nbrs=[u for (u,v) in E if v==z]+[v for (u,v) in E if u==z]
            if len(nbrs)!=2 or nbrs[0]==nbrs[1]: continue
            x,y=nbrs
            nR,ER,g2,a2,b2=del_vertex(n,E,z)
            mp={}; nxt=0
            for v in range(n):
                if v==z: continue
                mp[v]=nxt; nxt+=1
            Eadd=ER+[tuple(sorted((mp[x],mp[y])))]
            tot+=1; done+=1
            if d0!=2*Delta(nR,ER,g2,a2,b2)+Delta(nR,Eadd,g2,a2,b2): fails+=1
    res[n]=(tot,fails,nonzero)
print("peel n=9,10 (cases,fails,nonzeroDelta):",res)


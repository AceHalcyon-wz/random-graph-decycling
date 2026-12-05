# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
def cycles_all(n,edges,maxlen):
    adj=[set() for _ in range(n)]
    for a,b in edges: adj[a].add(b); adj[b].add(a)
    out=[]
    for start in range(n):
        stack=[(start,[start],1<<start)]
        while stack:
            v,path,mask=stack.pop()
            for w in adj[v]:
                if w==start and len(path)>=3:
                    out.append((mask,tuple(path))); continue
                if w<=start or (mask>>w)&1: continue
                if len(path)>=maxlen: continue
                stack.append((w,path+[w],mask|(1<<w)))
    return out
rng=Rng(41012); n,d,k=12,4,8
e=sample_dregular(n,d,rng,500)
c=cycles_all(n,e,k)
print('ncycles',len(c))
print(c[:5])
from collections import Counter
print(Counter(len(p) for m,p in c))

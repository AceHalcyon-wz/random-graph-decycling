# -*- coding: utf-8 -*-
"""R1560-F: (S,I) 染色 a-b 路径上的候选翻转谱（含 g 侧信息）。"""
import sys
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof
from collections import defaultdict, Counter

def path_edges(n,E,B,a,b):
    m=len(E); adj=defaultdict(list)
    for i in range(m):
        if B>>i&1:
            u,v=E[i]; adj[u].append((v,i)); adj[v].append((u,i))
    prev={a:None}; st=[a]
    while st:
        x=st.pop(0)
        for (y,i) in adj[x]:
            if y not in prev:
                prev[y]=(x,i); st.append(y)
    if b not in prev: return None
    seq=[]; cur=b
    while prev[cur] is not None:
        px,ei=prev[cur]; seq.append(ei); cur=px
    return seq[::-1]

def spectrum(name,n,E,g,a,b):
    m=len(E); full=(1<<m)-1
    dist=Counter(); perSI=[]
    for mask in range(1<<m):
        if not forest(n,E,mask) or not forest(n,E,full^mask): continue
        A=mask; B=full^mask
        if (typeof(label(n,E,A),g,a,b),typeof(label(n,E,B),g,a,b))!=("S","I"): continue
        LA=label(n,E,A)
        seq=path_edges(n,E,B,a,b)
        outs=[]
        for ei in seq:
            u,v=E[ei]
            if LA[u]==LA[v]: continue
            A2=A|(1<<ei); B2=B&~(1<<ei)
            t=(typeof(label(n,E,A2),g,a,b),typeof(label(n,E,B2),g,a,b))
            outs.append((t,ei))
        good=[o for o in outs if o[0] in (("T1","T2"),("P","T1"),("P","T2"))]
        dist[(len(outs),len(good))]+=1
        perSI.append((mask,outs))
    return dist, perSI

if __name__=="__main__":
    cases=[("C4",4,[(0,1),(1,2),(2,3),(3,0)]),
           ("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]),
           ("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)]),
           ("Q3",8,[(i,i+4) for i in range(4)]+[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4)])]
    for name,n,E in cases:
        agg=Counter()
        for g in range(n):
            for a in range(n):
                for b in range(n):
                    if len({g,a,b})<3: continue
                    d,_=spectrum(name,n,E,g,a,b)
                    for k,v in d.items(): agg[k]+=v
        print(name,"(#crosspath, #good) dist:",dict(sorted(agg.items())))


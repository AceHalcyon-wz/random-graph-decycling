# -*- coding: utf-8 -*-
"""R1561-C: 有序翻转二部图（source -> 有序 target）的度数结构与候选规范规则的注射/满射检验。"""
import sys
from collections import Counter, defaultdict
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof

ORD = {("T1","T2"),("P","T1"),("P","T2")}   # 有序目标型（A'型, B'型）

def arms(n,E,B,g,a,b):
    m=len(E); adj=defaultdict(list)
    for i in range(m):
        if B>>i&1:
            u,v=E[i]; adj[u].append((v,i)); adj[v].append((u,i))
    def path(s,t):
        prev={s:None}; dq=[s]
        while dq:
            x=dq.pop(0)
            for (y,i) in adj[x]:
                if y not in prev: prev[y]=(x,i); dq.append(y)
        out=set(); cur=t
        while prev[cur] is not None:
            px,ei=prev[cur]; out.add(ei); cur=px
        return out
    Pag=path(a,g); Pab=path(a,b); Pgb=path(g,b)
    lab={}
    for i in range(m):
        if not (B>>i&1): continue
        if i in Pag and i in Pab: lab[i]='a'
        elif i in Pgb and i in Pab: lab[i]='b'
        elif i in Pag and i in Pgb: lab[i]='g'
        else: lab[i]='?'
    return lab

def graph(n,E,g,a,b):
    m=len(E); full=(1<<m)-1
    src=set(); tgt=set()
    for mask in range(1<<m):
        if not forest(n,E,mask) or not forest(n,E,full^mask): continue
        tA=typeof(label(n,E,mask),g,a,b); tB=typeof(label(n,E,full^mask),g,a,b)
        if (tA,tB)==("S","I"): src.add(mask)
        elif (tA,tB) in ORD: tgt.add(mask)
    edges=[]   # (source, target, edge, (tA',tB'), arm)
    for A in src:
        B=full^A; LA=label(n,E,A); lab=arms(n,E,B,g,a,b)
        for i in range(m):
            if not (B>>i&1): continue
            u,v=E[i]
            if LA[u]==LA[v]: continue
            A2=A|(1<<i)
            tA=typeof(label(n,E,A2),g,a,b); tB=typeof(label(n,E,B&~(1<<i)),g,a,b)
            if (tA,tB) in ORD: edges.append((A,A2,i,(tA,tB),lab[i]))
    return src,tgt,edges

if __name__=="__main__":
    cases=[("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]),
           ("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)])]
    for name,n,E in cases:
        sdeg=Counter(); tdeg=Counter(); defects=[]
        for g in range(n):
            for a in range(n):
                for b in range(n):
                    if len({g,a,b})<3: continue
                    src,tgt,edges=graph(n,E,g,a,b)
                    if not src: continue
                    assert len(src)==len(tgt), (len(src),len(tgt))
                    sd=Counter(); td=Counter()
                    for (A,A2,i,t,arm) in edges: sd[A]+=1; td[A2]+=1
                    for A in src: sdeg[sd[A]]+=1
                    for A2 in tgt: tdeg[td[A2]]+=1
                    for A in src:
                        if sd[A]!=1: defects.append((g,a,b,A,bin(A),[ (bin(e[1]),e[3],e[4]) for e in edges if e[0]==A]))
        print(name,"source out-degree dist:",dict(sorted(sdeg.items())),"target in-degree dist:",dict(sorted(tdeg.items())))
        print("  #defect sources (deg!=1):",len(defects))
        for d in defects[:6]: print("   ",d)


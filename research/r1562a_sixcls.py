# -*- coding: utf-8 -*-
"""R1562-A: 六类翻转定理的门 + 归一化(换色)二部图度数结构。"""
import sys
from collections import Counter, defaultdict
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof

ORD = {("T1","T2"),("P","T1"),("P","T2")}
SWAPPED = {("T2","T1"),("T1","P"),("T2","P")}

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

ALLOWED = {("T1","a"),("T1","g"),("T2","b"),("T2","g"),("P","a"),("P","b")}

def audit(n,E,g,a,b):
    m=len(E); full=(1<<m)-1
    src=[]; tgt=set()
    for mask in range(1<<m):
        if not forest(n,E,mask) or not forest(n,E,full^mask): continue
        tA=typeof(label(n,E,mask),g,a,b); tB=typeof(label(n,E,full^mask),g,a,b)
        if (tA,tB)==("S","I"): src.append(mask)
        elif (tA,tB) in ORD: tgt.add(mask)
    sdeg=Counter(); tdeg=Counter(); badclass=0; missclass=0; edges=0
    for A in src:
        B=full^A; LA=label(n,E,A); lab=arms(n,E,B,g,a,b)
        for i in range(m):
            if not (B>>i&1): continue
            u,v=E[i]
            if LA[u]==LA[v]: continue
            A2=A|(1<<i); B2=B&~(1<<i)
            tA=typeof(label(n,E,A2),g,a,b); tB=typeof(label(n,E,B2),g,a,b)
            cls=(tA,lab[i])
            in6 = (tA,tB) in ORD or (tA,tB) in SWAPPED
            if in6 and cls not in ALLOWED: badclass+=1
            if (not in6) and cls in ALLOWED: missclass+=1
            if in6:
                edges+=1; sdeg[A]+=1
                # 归一化: 若 (tA,tB) 为交换型，则换色
                tg = A2 if (tA,tB) in ORD else B2
                tdeg[tg]+=1
    return src,tgt,sdeg,tdeg,badclass,missclass,edges

if __name__=="__main__":
    cases=[("C4",4,[(0,1),(1,2),(2,3),(3,0)]),
           ("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]),
           ("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)]),
           ("tri-tri",5,[(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)]),
           ("Q3",8,[(i,i+4) for i in range(4)]+[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4)])]
    for name,n,E in cases:
        S=Counter(); T=Counter(); bc=mc=ed=0; deficits=[]
        for g in range(n):
            for a in range(n):
                for b in range(n):
                    if len({g,a,b})<3: continue
                    src,tgt,sdeg,tdeg,bad,miss,edges=audit(n,E,g,a,b)
                    if not src: continue
                    bc+=bad; mc+=miss; ed+=edges
                    assert len(src)==len(tgt), (len(src),len(tgt))
                    for A in src: S[sdeg[A]]+=1
                    for tg in tgt:
                        T[tdeg[tg]]+=1
                        if tdeg[tg]!=2: deficits.append((g,a,b,bin(tg),tdeg[tg]))
        print(name,"src outdeg:",dict(sorted(S.items())),"tgt indeg:",dict(sorted(T.items())),
              "badclass:",bc,"missclass:",mc,"#edges:",ed,"#nondeg2 targets:",len(deficits))


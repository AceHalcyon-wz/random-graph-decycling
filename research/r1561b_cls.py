# -*- coding: utf-8 -*-
"""R1561-B: 有效翻转的臂/块对分类 + 目标侧反向谱(2-正则性核查)。"""
import sys
from collections import Counter, defaultdict
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof

RHS = {("T1","T2"),("P","T1"),("P","T2"),("T2","T1"),("T1","P"),("T2","P")}

def term_arms(n,E,B,g,a,b):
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

def classify(n,E,A,B,i,g,a,b,LA,lab):
    u,v=E[i]; bu,bv=LA[u],LA[v]
    A2=A|(1<<i); B2=B&~(1<<i)
    tA=typeof(label(n,E,A2),g,a,b); tB=typeof(label(n,E,B2),g,a,b)
    return (tA,tB),lab[i],frozenset((bu,bv))

def audit(n,E,g,a,b):
    m=len(E); full=(1<<m)-1
    src=[]; tgt=set()
    for mask in range(1<<m):
        if not forest(n,E,mask) or not forest(n,E,full^mask): continue
        tA=typeof(label(n,E,mask),g,a,b); tB=typeof(label(n,E,full^mask),g,a,b)
        if (tA,tB)==("S","I"): src.append(mask)
        elif (tA,tB) in RHS: tgt.add(mask)
    recs={}
    for A in src:
        B=full^A; LA=label(n,E,A); lab=term_arms(n,E,B,g,a,b)
        vals=[]
        for i in range(m):
            if not (B>>i&1): continue
            u,v=E[i]
            if LA[u]==LA[v]: continue
            t,arm,bp=classify(n,E,A,B,i,g,a,b,LA,lab)
            if t in RHS: vals.append((i,t,arm))
        recs[A]=vals
    return src,recs,tgt

if __name__=="__main__":
    cases=[("C4",4,[(0,1),(1,2),(2,3),(3,0)]),
           ("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]),
           ("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)])]
    for name,n,E in cases:
        classdist=Counter(); combo=Counter(); tgtdeg=Counter()
        for g in range(n):
            for a in range(n):
                for b in range(n):
                    if len({g,a,b})<3: continue
                    src,recs,tgt=audit(n,E,g,a,b)
                    if not src: continue
                    backdeg=Counter()
                    for A,vals in recs.items():
                        combo[tuple(sorted((t[0],t[1]) for _,t,_ in vals))]+=1
                        for i,t,arm in vals:
                            classdist[(t[0],arm)]+=1
                            backdeg[(A|(1<<i))]+=1
                    for tg,d in backdeg.items(): tgtdeg[d]+=1
                    missing=[x for x in tgt if x not in backdeg]
                    if missing: print("  triple",(g,a,b),"targets w/o preimage:",len(missing))
                    extra=[x for x in backdeg if x not in tgt]
                    if extra: print("  triple",(g,a,b),"extra images:",len(extra))
        print(name,"class(tA,arm):",dict(sorted(classdist.items())))
        print("   image-type-combo:",dict(sorted(combo.items())))
        print("   target in-degree dist:",dict(sorted(tgtdeg.items())))


# -*- coding: utf-8 -*-
"""R1562-B: 规范选边规则的注射/满射检验（归一化六类翻转）。"""
import sys
from collections import Counter, defaultdict
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof

ORD = {("T1","T2"),("P","T1"),("P","T2")}
SWAP = {("T2","T1"),("T1","P"),("T2","P")}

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

def collect(n,E,g,a,b):
    m=len(E); full=(1<<m)-1
    src=[]; tgt=set()
    for mask in range(1<<m):
        if not forest(n,E,mask) or not forest(n,E,full^mask): continue
        tA=typeof(label(n,E,mask),g,a,b); tB=typeof(label(n,E,full^mask),g,a,b)
        if (tA,tB)==("S","I"): src.append(mask)
        elif (tA,tB) in ORD: tgt.add(mask)
    flips={}
    for A in src:
        B=full^A; LA=label(n,E,A); lab=arms(n,E,B,g,a,b)
        lst=[]
        for i in range(m):
            if not (B>>i&1): continue
            u,v=E[i]
            if LA[u]==LA[v]: continue
            A2=A|(1<<i); B2=B&~(1<<i)
            tA=typeof(label(n,E,A2),g,a,b); tB=typeof(label(n,E,B2),g,a,b)
            if (tA,tB) in ORD: lst.append((i,lab[i],A2,(tA,tB),0))
            elif (tA,tB) in SWAP: lst.append((i,lab[i],B2,(tB,tA),1))
        flips[A]=lst
    return src,tgt,flips

ARMORD={'a':0,'b':1,'g':2}
RULES={
 'min_edge':      lambda lst: min(lst,key=lambda t:(t[0],)),
 'min_arm_edge':  lambda lst: min(lst,key=lambda t:(ARMORD[t[1]],t[0])),
 'max_arm_edge':  lambda lst: min(lst,key=lambda t:(-ARMORD[t[1]],t[0])),
 'min_swap_edge': lambda lst: min(lst,key=lambda t:(t[4],t[0])),
 'min_arm_swap':  lambda lst: min(lst,key=lambda t:(t[4],ARMORD[t[1]],t[0])),
}

if __name__=="__main__":
    cases=[("C4",4,[(0,1),(1,2),(2,3),(3,0)]),
           ("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]),
           ("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)]),
           ("tri-tri",5,[(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)]),
           ("Q3",8,[(i,i+4) for i in range(4)]+[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4)])]
    for name,n,E in cases:
        stats={k:Counter() for k in RULES}
        for g in range(n):
            for a in range(n):
                for b in range(n):
                    if len({g,a,b})<3: continue
                    src,tgt,flips=collect(n,E,g,a,b)
                    if not src: continue
                    for rn,rule in RULES.items():
                        img={}; ok=True
                        for A in src:
                            if not flips[A]: ok=False; break
                            ch=rule(flips[A]); T=ch[2]
                            if T in img: stats[rn]['collision']+=1; ok=False; break
                            img[T]=A
                        if ok:
                            stats[rn]['ok_triples']+=1
                            if set(img)!=tgt: stats[rn]['missing']+=len(tgt-set(img))
                        else:
                            stats[rn]['fail_triples']+=1
        print("==",name)
        for rn in RULES: print("   ",rn,dict(stats[rn]))


# -*- coding: utf-8 -*-
"""R1561-A: (S,I) 染色到 RHS 的全部有效单边翻转谱 + 终端 Y-臂刻画数值核对。"""
import sys
from collections import Counter, defaultdict
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof

RHS = {("T1","T2"),("P","T1"),("P","T2"),("T2","T1"),("T1","P"),("T2","P")}

def arms(n,E,B,g,a,b):
    """返回每条 B 边的臂标签: 'a','b','g' (该边在对应终端到中位点的臂上) 或 None"""
    m=len(E); adj=defaultdict(list)
    for i in range(m):
        if B>>i&1:
            u,v=E[i]; adj[u].append((v,i)); adj[v].append((u,i))
    def bfs(s):
        prev={s:None}; dq=[s]
        while dq:
            x=dq.pop(0)
            for (y,i) in adj[x]:
                if y not in prev: prev[y]=(x,i); dq.append(y)
        return prev
    med=None
    prevs={t:bfs(t) for t in (g,a,b)}
    # median = vertex common to the three paths
    paths={}
    for t in (g,a,b):
        path=[]; cur=t
        while prevs[t][cur] is not None:
            px,ei=prevs[t][cur]; path.append(ei); cur=px
        paths[t]=set(path)
    # median is intersection point; arms: edges in exactly one of paths? g-arm = P_ga ∩ P_gb
    Pa,Pb,Pg=paths[a],paths[b],paths[g]
    lab={}
    for i in range(m):
        if not (B>>i&1): continue
        ina, inb, ing = i in Pa, i in Pb, i in Pg
        if ina and ing: lab[i]='a'
        elif inb and ing: lab[i]='b'
        elif ina and inb: lab[i]='g'
        else: lab[i]=None
    return lab

def audit(name,n,E,g,a,b,verbose=False):
    m=len(E); full=(1<<m)-1
    src=[]; tgt={}
    for mask in range(1<<m):
        if not forest(n,E,mask) or not forest(n,E,full^mask): continue
        A=mask; B=full^mask
        tA=typeof(label(n,E,A),g,a,b); tB=typeof(label(n,E,B),g,a,b)
        if (tA,tB)==("S","I"): src.append(mask)
        elif (tA,tB) in RHS: tgt[mask]=(tA,tB)
    cnt=Counter(); goodmap=defaultdict(list); armcheck=[0,0]
    for A in src:
        B=full^A; LA=label(n,E,A); lab=arms(n,E,B,g,a,b)
        gs=[]
        for i in range(m):
            if not (B>>i&1): continue
            u,v=E[i]
            if LA[u]==LA[v]: continue
            A2=A|(1<<i); B2=B&~(1<<i)
            t=(typeof(label(n,E,A2),g,a,b),typeof(label(n,E,B2),g,a,b))
            if t in RHS:
                gs.append((i,t,lab[i]))
                # 核对臂条件
                blocks=frozenset((LA[u],LA[v]))
                ok=False
                if t[0]=="T1" and lab[i]=='a': ok=True
                if t[0]=="T2" and lab[i]=='b': ok=True
                if t[0]=="P" and lab[i] in ('a','b'): ok=True
                armcheck[0]+=1; armcheck[1]+= (1 if ok else 0)
        cnt[len(gs)]+=1; goodmap[A]=gs
    return dict(src=len(src),tgt=len(tgt),dist=dict(sorted(cnt.items())),arm=tuple(armcheck),
                goodmap=goodmap, tgtset=set(tgt))

if __name__=="__main__":
    cases=[("C4",4,[(0,1),(1,2),(2,3),(3,0)]),
           ("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]),
           ("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)]),
           ("tri-tri",5,[(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)])]
    for name,n,E in cases:
        agg=Counter(); armt=[0,0]; tot_t=Counter()
        for g in range(n):
            for a in range(n):
                for b in range(n):
                    if len({g,a,b})<3: continue
                    r=audit(name,n,E,g,a,b)
                    if r['src']==0: continue
                    for k,v in r['dist'].items(): agg[k]+=v
                    armt[0]+=r['arm'][0]; armt[1]+=r['arm'][1]
                    tot_t[len(r['tgtset'])]+=0
        print(name,"#validflips per source:",dict(sorted(agg.items())),"arm-cond ok:",armt)


# -*- coding: utf-8 -*-
"""R1560-C: 修正版候选双射 Phi:
 (S,I) 染色: A 三块(Vg,Va,Vb), B 生成树.
 f := B 内唯一 a->b 路径上, 自 a 起第一条跨 A-块的 B 边.
 Phi(A,B) = (A+f, B-f).
检验 (a) 像类型 (b) 单射 (c) 满射.
"""
import itertools, random
from collections import defaultdict, Counter

def uf(n):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    def uni(x,y):
        rx,ry=find(x),find(y)
        if rx==ry: return False
        par[rx]=ry; return True
    return find,uni,par

def forest(n,E,sub):
    find,uni,par=uf(n)
    for i,(u,v) in enumerate(E):
        if sub>>i&1:
            if not uni(u,v): return False
    return True

def label(n,E,sub):
    find,uni,par=uf(n)
    for i,(u,v) in enumerate(E):
        if sub>>i&1: uni(u,v)
    lab={}; out=[]
    for v in range(n):
        r=find(v)
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return out

def typeof(L,g,a,b):
    pg,pa,pb=L[g],L[a],L[b]
    if pg==pa==pb: return "I"
    if pg==pa: return "T1"
    if pg==pb: return "T2"
    if pa==pb: return "P"
    return "S"

def eta(ta,tb):
    return ((ta=="S")*(tb=="I")-(ta=="T1")*(tb=="T2")-(ta=="P")*(1-(tb=="I")))

def phi(n,E,A,B,g,a,b):
    """return (A2,B2,tA2,tB2) or None"""
    m=len(E); LA=label(n,E,A)
    adj=defaultdict(list)
    for i in range(m):
        if B>>i&1:
            u,v=E[i]; adj[u].append((v,i)); adj[v].append((u,i))
    # BFS a->b in B (tree)
    prev={a:None}; st=[a]
    while st:
        x=st.pop(0)
        for (y,i) in adj[x]:
            if y not in prev:
                prev[y]=(x,i); st.append(y)
    if b not in prev: return None
    # path edges ordered from a to b
    seq=[]; cur=b
    while prev[cur] is not None:
        px,ei=prev[cur]; seq.append(ei); cur=px
    seq=seq[::-1]     # edge indices along a->b
    f=None
    for ei in seq:
        u,v=E[ei]
        if LA[u]!=LA[v]: f=ei; break
    if f is None: return None
    A2=A|(1<<f); B2=B&~(1<<f)
    LA2=label(n,E,A2); LB2=label(n,E,B2)
    return A2,B2,typeof(LA2,g,a,b),typeof(LB2,g,a,b)

def test(n,E,g,a,b):
    m=len(E); full=(1<<m)-1
    SIs=[]; tgts=set()
    for mask in range(1<<m):
        if mask and not forest(n,E,mask): continue
        if not forest(n,E,full^mask): continue
        LA=label(n,E,mask); LB=label(n,E,full^mask)
        tA=typeof(LA,g,a,b); tB=typeof(LB,g,a,b)
        if (tA,tB)==("S","I"): SIs.append(mask)
        elif (tA,tB) in (("T1","T2"),("P","T1"),("P","T2")): tgts.add(mask)
    img={}; types=Counter(); bad=0
    for mask in SIs:
        r=phi(n,E,mask,full^mask,g,a,b)
        if r is None: bad+=1; continue
        A2,B2,tA2,tB2=r
        types[(tA2,tB2)]+=1
        if A2 in img: bad+=1
        img[A2]=mask
    return dict(SI=len(SIs),tgt=len(tgts),bad=bad,types=dict(types),
                inj=len(img)==len(SIs)-bad, surj=set(img)==tgts,
                extra=len(set(img)-tgts), missing=len(tgts-set(img)))

def run(name,n,E,maxq=None):
    triples=[(g,a,b) for g in range(n) for a in range(n) for b in range(n) if len({g,a,b})==3]
    if maxq: triples=triples[:maxq]
    agg=Counter()
    for t in triples:
        r=test(n,E,*t)
        agg['triples']+=1; agg['SI']+=r['SI']; agg['tgt']+=r['tgt']; agg['bad']+=r['bad']
        agg['inj_fail']+=0 if r['inj'] else 1; agg['surj_fail']+=0 if r['surj'] else 1
        agg['extra']+=r['extra']; agg['missing']+=r['missing']
        for k,v in r['types'].items(): agg[str(k)]+=v
    print(name,"n=%d m=%d"%(n,len(E)),dict(agg))

if __name__=="__main__":
    run("C4",4,[(0,1),(1,2),(2,3),(3,0)])
    run("C4p",4,[(0,1),(1,2),(2,3),(3,0),(0,0)])  # ignore self-loop
    run("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)])
    run("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)])
    run("tri-tri",5,[(0,1),(0,2),(0,3),(1,3),(1,4),(2,4)])
    run("Q3",8,[(i,i+4) for i in range(4)]+[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4)],maxq=24)
    print("done")


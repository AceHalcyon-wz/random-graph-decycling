# -*- coding: utf-8 -*-
"""R1560-B: m=2n-4 上候选双射 Phi:
 (S,I) 染色 (A 三块含 g|a|b, B 生成树)  ->  (A+f, B-f),
 f := 收缩树中 a->b 路径上贴着 a-块的那条 B 边。
检验: (a) Phi 像是目标型 (T1,T2)/(P,T1)/(P,T2); (b) 单射; (c) 满射(= 目标集)。
"""
import itertools, random
from collections import defaultdict, Counter

def make_ufs(n):
    par=list(range(n))
    def f(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    def u(x,y):
        rx,ry=f(x),f(y)
        if rx==ry: return False
        par[rx]=ry; return True
    return f,u,par

def forest(n, edges, subset):
    f,u,par=make_ufs(n)
    for i,(u_,v_) in enumerate(edges):
        if subset>>i & 1:
            if not u(u_,v_): return False
    return True

def comp_label(n, edges, subset):
    f,u,par=make_ufs(n)
    for i,(u_,v_) in enumerate(edges):
        if subset>>i & 1: u(u_,v_)
    lab={}; out=[]
    for v in range(n):
        r=f(v)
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
    return ((ta=="S")*(tb=="I") - (ta=="T1")*(tb=="T2") - (ta=="P")*(1-(tb=="I")))

def test_graph(n, E, g, a, b, report=None):
    m=len(E)
    allmask=(1<<m)-1
    SIs=[]; targets=[]
    for mask in range(1<<m):
        if not forest(n,E,mask): continue
        if not forest(n,E,allmask^mask): continue
        LA=comp_label(n,E,mask); LB=comp_label(n,E,allmask^mask)
        tA=typeof(LA,g,a,b); tB=typeof(LB,g,a,b)
        if tA=="S" and tB=="I": SIs.append(mask)
        elif (tA,tB) in (("T1","T2"),("P","T1"),("P","T2")): targets.append((mask,tA,tB))
    # apply Phi
    imgs=Counter(); bad=0; phimap={}
    for mask in SIs:
        A=mask; B=allmask^mask
        LA=comp_label(n,E,A)
        # blocks of A
        blocks=defaultdict(list)
        for v in range(n): blocks[LA[v]].append(v)
        bg,ba,bb=LA[g],LA[a],LA[b]
        # cross-block B edges
        cross=[(i,E[i][0],E[i][1],LA[E[i][0]],LA[E[i][1]]) for i in range(m)
               if (B>>i&1) and LA[E[i][0]]!=LA[E[i][1]]]
        # adjacency tree over blocks
        adj=defaultdict(list)
        for (i,u_,v_,bu,bv) in cross:
            adj[bu].append((bv,i)); adj[bv].append((bu,i))
        # BFS from ba to bb
        prev={ba:(None,None)}; stack=[ba]
        while stack:
            x=stack.pop(0)
            for (y,i) in adj[x]:
                if y not in prev:
                    prev[y]=(x,i); stack.append(y)
        if bb not in prev: bad+=1; continue
        # first edge from ba side: walk path from bb back to ba, take last edge
        seq=[]; cur=bb
        while cur!=ba:
            px,ei=prev[cur]; seq.append((cur,px,ei)); cur=px
        # path edges in order a->b: reverse
        seq=seq[::-1]
        # seq[i] = (child, parent, edge) where child is farther from a; last is (bb, ..., e) with e adjacent to bb
        # the edge adjacent to ba is the FIRST one in reversed order -> seq[-1]'s edge? careful
        e_idx=seq[0][2] if False else None
        # path from ba to bb: nodes ba = x0, x1, ..., xk = bb; edges (x_{j-1},x_j)
        # seq built from bb backwards: seq[0]=(bb, parent, e_k), ..., seq[-1]=(x1, ba, e_1)
        e_idx=seq[-1][2]     # edge adjacent to ba  (i.e. e_1)
        A2=A|(1<<e_idx); B2=B&~(1<<e_idx)
        LA2=comp_label(n,E,A2); LB2=comp_label(n,E,B2)
        t2=(typeof(LA2,g,a,b),typeof(LB2,g,a,b))
        imgs[t2]+=1
        key=A2
        if key in phimap: bad+=1
        phimap[key]=mask
    tgt=set(mask for (mask,_,_) in targets)
    img=set(phimap.keys())
    return dict(SI=len(SIs), tgt=len(targets), imgs=dict(imgs), bad=bad,
                inj=(len(phimap)==len(SIs)), surj=(img==tgt),
                extra=len(img-tgt), missing=len(tgt-img),
                eq=(len(SIs)==len(targets)))

def run(name,n,E,quads=None):
    res=[]
    triples=[(g,a,b) for g in range(n) for a in range(n) for b in range(n) if len({g,a,b})==3]
    for (g,a,b) in triples[:quads]:
        res.append(test_graph(n,E,g,a,b))
    agg=Counter()
    for r in res:
        agg['triples']+=1; agg['SIsum']+=r['SI']; agg['tgtsum']+=r['tgt']
        agg['bad']+=r['bad']; agg['inj_fail']+= (0 if r['inj'] else 1)
        agg['surj_fail']+=(0 if r['surj'] else 1); agg['extra']+=r['extra']; agg['missing']+=r['missing']
        for k,v in r['imgs'].items(): agg['img_'+str(k)]+=v
    print(name, "n=%d m=%d"%(n,len(E)), dict(agg))

if __name__=="__main__":
    K4=[(i,j) for i in range(4) for j in range(i+1,4)]
    run("C4",4,[(0,1),(1,2),(2,3),(3,0)])
    run("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)])
    run("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)])
    run("tri-tri",5,[(0,1),(0,2),(0,3),(1,3),(1,4),(2,4)])
    run("Q3",8,[(i,i+4) for i in range(4)]+[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4)],quads=24)
    print("done")


# -*- coding: utf-8 -*-
"""R1566-A 试验（修正方向）：边界 m=2n-4，下转移 = 负类 (t_A=2块) 移一条 A 边到 B，
落 (S,I)。检查二部图连通分支是否逐个平衡（负类数=SI 数）。"""
import sys, random
sys.path.insert(0,'research')
def forest(n,edges,mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            a,b=find(u),find(v)
            if a==b: return False
            par[a]=b
    return True
def typeof(n,edges,mask,t0,t1,t2):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            a,b=find(u),find(v)
            if a!=b: par[a]=b
    p=[find(i) for i in range(n)]
    pg,pa,pb=p[t0],p[t1],p[t2]
    if pg==pa==pb: return 'I'
    if pg==pa: return 'T1'
    if pg==pb: return 'T2'
    if pa==pb: return 'P'
    return 'S'
NEG={('P','T1'),('P','T2'),('T1','T2')}
def boundary(rng,n):
    m=2*n-4
    cand=[(i,j) for i in range(n) for j in range(i+1,n) if not (i<3 and j<3)]
    while True:
        E=[tuple(sorted(e)) for e in rng.sample(cand,m)]
        p=list(range(n))
        def f(x):
            while p[x]!=x: p[x]=p[p[x]]; x=p[x]
            return x
        for u,v in E:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
        if len({f(i) for i in range(n)})==1: return E
def analyze(n,E):
    m=len(E); full=(1<<m)-1
    typ=[None]*(full+1); forc=[False]*(full+1)
    for mask in range(full+1):
        forc[mask]=forest(n,E,mask); typ[mask]=typeof(n,E,mask,0,1,2)
    L=[a for a in range(full+1) if forc[a] and forc[full^a] and (typ[a],typ[full^a]) in NEG]
    R=[a for a in range(full+1) if forc[a] and forc[full^a] and (typ[a],typ[full^a])==('S','I')]
    adj={}
    for a in L:
        adj.setdefault(('L',a),[])
        for i in range(m):
            if a>>i & 1:
                b=a & ~(1<<i)
                if forc[b] and forc[full^b] and (typ[b],typ[full^b])==('S','I'):
                    t=('R',b); adj.setdefault(t,[]); adj[('L',a)].append(t); adj[t].append(('L',a))
    # isolated nodes too
    for a in R: adj.setdefault(('R',a),[])
    seen=set(); bad=0; comps=0; sizes=[]
    for s in list(adj):
        if s in seen: continue
        comps+=1; stack=[s]; seen.add(s); cL=cR=0
        while stack:
            x=stack.pop()
            if x[0]=='L': cL+=1
            else: cR+=1
            for y in adj.get(x,[]):
                if y not in seen: seen.add(y); stack.append(y)
        sizes.append((cL,cR))
        if cL!=cR: bad+=1
    return len(L),len(R),comps,bad,sizes
rng=random.Random(20261023)
tot=0; badsum=0; dsum=0; rows=[]; examples=[]
for n in (5,6,7):
    for tr in range(10):
        E=boundary(rng,n)
        nl,nr,comps,bad,sizes=analyze(n,E)
        tot+=1; badsum+=bad; dsum+=nl-nr
        rows.append((n,len(E),nl,nr,comps,bad))
        if bad==0 and nl>0: examples.append((n,E,sizes[:6]))
print("graphs",tot,"unbalanced_components",badsum,"delta_sum",dsum)
for r in rows: print(r)
print("balanced examples (first 3):")
for e in examples[:3]: print(e[0],e[1],e[2])


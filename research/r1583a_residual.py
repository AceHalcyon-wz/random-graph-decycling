
# -*- coding: utf-8 -*-
# R1583: residual class (all non-terminal deg >= 4, m=2n-4) - shape theorem window extension
import itertools, sys, json
def labels(n, edges, mask):
    par=list(range(n))
    def f(a):
        while par[a]!=a:
            par[a]=par[par[a]]; a=par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            a,b=f(u),f(v)
            if a!=b: par[a]=b
    mp={}; out=[0]*n
    for i in range(n):
        r=f(i)
        if r not in mp: mp[r]=len(mp)
        out[i]=mp[r]
    return out, len(mp)
def sgn(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if (tA,tB) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
    return 0
def Sboth(n, edges):
    m=len(edges); full=(1<<m)-1; u=v=0
    for mask in range(1<<m):
        labA,cA=labels(n,edges,mask)
        if cA!=n-bin(mask).count('1'): continue
        labB,cB=labels(n,edges,full^mask)
        if cB!=n-bin(full^mask).count('1'): continue
        t=sgn((labA[0],labA[1],labA[2]),(labB[0],labB[1],labB[2]))
        if t==0: continue
        if (cA,cB)==(3,1): u+=t
        elif (cA,cB)==(2,2): v+=t
        else: return ('BADLEVEL',cA,cB)
    return u,v
def circulant4(v):
    return [(i,(i+1)%v) for i in range(v)]+[(i,(i+2)%v) for i in range(v)]
def canon(E):
    return sorted({tuple(sorted(e)) for e in E})
def build(v, d1, d2, attach):
    # non-terminals labeled 3..3+v-1; H 4-regular circulant; delete edges d1,d2; attach terminals
    base=circulant4(v)
    E=[(3+a,3+b) for (a,b) in base]
    bad=set([tuple(sorted((3+d1[0],3+d1[1]))),tuple(sorted((3+d2[0],3+d2[1])))])
    E=[e for e in E if tuple(sorted(e)) not in bad]
    # attach: attach is list of (terminal, nonterminal index) with count 4
    for (t,x) in attach: E.append((t,3+x))
    return canon(E)
def check(n,E):
    deg={i:0 for i in range(n)}
    for (a,b) in E: deg[a]+=1; deg[b]+=1
    m=len(E); ok = (m==2*n-4) and all(deg[i]>=4 for i in range(3,n)) and sum(deg[t] for t in range(3))<=4
    return ok,m,deg
res=[]
for n in [9,10,11]:
    v=n-3
    variants=[]
    # choose two disjoint deleted edges and 4 attachment slots among the 4 deg-3 vertices
    variants.append(((0,1),(2,3),[(0,0),(0,1),(1,2),(2,3)]))
    variants.append(((0,2),(1,3),[(0,0),(0,2),(1,1),(2,3)]))
    variants.append(((0,1),(2,3),[(0,0),(0,2),(1,1),(2,3)]))
    for vi,(d1,d2,att) in enumerate(variants):
        E=build(v,d1,d2,att)
        ok,m,deg=check(n,E)
        if not ok:
            res.append(dict(n=n,variant=vi,skip=True,m=m)); continue
        u,w=Sboth(n,E)
        res.append(dict(n=n,variant=vi,m=m,u=u,v=w,shape=(u+w==0),deg=[deg[i] for i in range(n)],E=[[a,b] for a,b in E],seed=vi))
        print('n=%d var=%d m=%d u=%d v=%d shape=%s'%(n,vi,m,u,w,u+w==0), flush=True)
json.dump(res, open('research/r1583a_residual.json','w'))
print('DONE', len(res))

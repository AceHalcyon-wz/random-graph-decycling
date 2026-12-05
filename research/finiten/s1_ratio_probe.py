import sys, itertools, random
from fractions import Fraction as Fr
sys.path.insert(0,'.')
from second_shell_electrical import forest_counts, connected
from cone_edges_phi_verify import contract_full

def components(n, edges, ie, jf):
    ed=[e for i,e in enumerate(edges) if i!=ie]
    ef=[e for i,e in enumerate(edges) if i!=jf]
    efd=[e for i,e in enumerate(ed) if i!=(jf-(1 if jf>ie else 0))]
    if not (connected(n,ed) and connected(n,efd)): return None
    ZG,ZDe,ZDf,ZDef=forest_counts(n,edges),forest_counts(n,ed),forest_counts(n,ef),forest_counts(n,efd)
    def tau(c,k):
        idx=n-k
        return c[idx] if 0<=idx<len(c) else 0
    def Q(c):
        t1=tau(c,1); t2=tau(c,2)
        return Fr(t2,t1) if t1 else None
    vals=[Q(ZG),Q(ZDe),Q(ZDf),Q(ZDef)]
    if None in vals: return None
    A=tau(ZDe,1)*tau(ZDf,1); B=tau(ZG,1)*tau(ZDef,1)
    return A*(vals[1]+vals[2])-B*(vals[0]+vals[3])

def main():
    rng=random.Random(1971)
    tot=0; pos=0; ratios=[]
    worst=None
    for _ in range(400):
        n=rng.randint(5,8)
        allp=list(itertools.combinations(range(n),2))
        m=rng.randint(n,min(len(allp)-1,n+7))
        edges=rng.sample(allp,m)
        if not connected(n,edges): continue
        cands=[]
        for v in range(n):
            nb=sorted(set([y for (x,y) in edges if x==v]+[x for (x,y) in edges if y==v]))
            for u,w in itertools.combinations(nb,2): cands.append((u,v,w))
        if not cands: continue
        u,v,w=rng.choice(cands)
        def eidx(a,b):
            for i,(x,y) in enumerate(edges):
                if {x,y}=={a,b}: return i
            return None
        ie,jf=eidx(u,v),eidx(v,w)
        h1p=components(n,edges,ie,jf)
        if h1p is None: continue
        non=[e for e in allp if e not in edges]
        if not non: continue
        g=rng.choice(non)
        edges2=edges+[g]
        h1_plus=components(n,edges2,ie,jf)
        if h1_plus is None: continue
        gi=edges2.index(g)
        n2,e2,img=contract_full(n,edges2,gi)
        def eidx2(a,b,ee):
            for i,(x,y) in enumerate(ee):
                if {x,y}=={a,b}: return i
            return None
        ie2=eidx2(img[u],img[v],e2); jf2=eidx2(img[v],img[w],e2)
        if ie2 is None or jf2 is None: continue
        h1_c=components(n2,e2,ie2,jf2)
        if h1_c is None or h1_c<=0: continue
        tot+=1
        deficit=h1p-h1_plus
        if deficit>0:
            pos+=1
            r=deficit/h1_c
            ratios.append(float(r))
            if worst is None or r>worst[0]:
                worst=(r, n, sorted(edges), g, (u,v,w), deficit, h1_c)
    print('cases',tot,'deficit>0',pos)
    if ratios:
        ratios.sort()
        print('deficit/H1(H/g): min %.3g median %.3g max %.3g'%(ratios[0],ratios[len(ratios)//2],ratios[-1]))
        print('worst',worst)

if __name__ == '__main__':
    main()

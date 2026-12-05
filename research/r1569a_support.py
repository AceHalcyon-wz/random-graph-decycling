import itertools, random

def dsu_label(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if not (mask>>i)&1: continue
        ru,rv=find(u),find(v)
        if ru==rv: return None
        par[ru]=rv
    return tuple(find(v) for v in range(n))

def ftype(lab, g, a, b):
    lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

def classify(n, edges, g,a,b):
    m=len(edges); full=(1<<m)-1
    cnt={}
    for mask in range(1<<m):
        A=dsu_label(n,edges,mask)
        if A is None: continue
        B=dsu_label(n,edges,full^mask)
        if B is None: continue
        ta=ftype(A,g,a,b); tb=ftype(B,g,a,b)
        cnt[(ta,tb)]=cnt.get((ta,tb),0)+1
    d=cnt.get(('S','I'),0)-cnt.get(('P','T1'),0)-cnt.get(('P','T2'),0)-cnt.get(('T1','T2'),0)
    return cnt, d

def cube():
    return 8, [(i, i^d) for i in range(8) for d in (1,2,4) if i < (i^d)]

def random_hardcore(n, seed):
    # m=2n-4, connected, nonterminal deg>=3, terminals pairwise nonadjacent, no terminal-terminal edges
    rng=random.Random(seed)
    terms=(0,1,2)
    verts=list(range(n))
    for _ in range(2000):
        edges=[]; deg=[0]*n
        # build: random graph with m edges
        m=2*n-4
        allE=[(i,j) for i in range(n) for j in range(i+1,n)]
        rng.shuffle(allE)
        # crude rejection sampling
        E=allE[:m]
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if any(deg[t]==0 for t in terms): continue
        if any(deg[t]<3 for t in range(3,n)): continue
        # connected?
        par=list(range(n))
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for (u,v) in E:
            ru,rv=find(u),find(v)
            if ru!=rv: par[ru]=rv
        if len(set(find(v) for v in verts))>1: continue
        # terminal-terminal edges?
        if any((u in terms and v in terms) for (u,v) in E): continue
        # 2-connected check: no cut vertex
        ok2=True
        for cut in range(n):
            keep=[v for v in range(n) if v!=cut]
            idx={v:i for i,v in enumerate(keep)}
            E2=[(idx[u],idx[v]) for (u,v) in E if u in idx and v in idx]
            n2=len(keep)
            par2=list(range(n2))
            def f2(x):
                while par2[x]!=x: par2[x]=par2[par2[x]]; x=par2[x]
                return x
            for (u,v) in E2:
                ru,rv=f2(u),f2(v)
                if ru!=rv: par2[ru]=rv
            if len(set(f2(v) for v in range(n2)))>1: ok2=False; break
        if not ok2: continue
        return n, sorted(E), terms
    return None

n,E=cube()
cnt,d=classify(n,E,0,3,5)
print('Q3 terms (0,3,5): d =',d)
print('positive',cnt.get(('S','I'),0),'negatives',cnt.get(('P','T1'),0),cnt.get(('P','T2'),0),cnt.get(('T1','T2'),0))
print('zero-type classes', cnt.get(('T1','T1'),0), cnt.get(('T2','T2'),0), cnt.get(('P','P'),0))
print('support keys', sorted(cnt.keys()))
import random, sys
from functools import lru_cache

def labels_of(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    return tuple(find(x) for x in range(n))

def type_of(lab, terms):
    g,a,b=terms
    lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

def matrix_counts(n, edges, terms):
    m=len(edges); full=(1<<m)-1; M={}
    for mask in range(1<<m):
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        key=(type_of(la,terms),type_of(lb,terms))
        M[key]=M.get(key,0)+1
    return M

def delta_count(n, edges, terms):
    M=matrix_counts(n,edges,terms)
    d=0
    for (ta,tb),c in M.items():
        if ta=='S' and tb=='I': d+=c
        elif ta=='P' and tb=='T1': d-=c
        elif ta=='P' and tb=='T2': d-=c
        elif ta=='T1' and tb=='T2': d-=c
    return d

def subset(n, edges, terms, keep):
    # keep is list of vertices to keep; relabel
    idx={v:i for i,v in enumerate(keep)}
    e2=[(idx[u],idx[v]) for (u,v) in edges if u in idx and v in idx]
    return len(keep), e2, tuple(idx[t] for t in terms)

def test_leaf(n,edges,terms,z):
    keep=[v for v in range(n) if v!=z]
    n0,e0,t0=subset(n,edges,terms,keep)
    return 2*delta_count(n0,e0,t0), delta_count(n,edges,terms)

def test_deg2(n,edges,terms,z,x,y):
    keep=[v for v in range(n) if v!=z]
    n0,e0,t0=subset(n,edges,terms,keep)
    ix=keep.index(x); iy=keep.index(y)
    e1=list(e0); e1.append((ix,iy))
    return 2*delta_count(n0,e0,t0)+delta_count(n0,e1,t0), delta_count(n,edges,terms)

def test_path(n,edges,terms,h,s,t):
    n2=n+ (h-1); e2=list(edges); cur=s
    for i in range(h-1):
        e2.append((cur,n+ i)); cur=n+i
    e2.append((cur,t))
    e3=list(edges); e3.append((s,t))
    return (2**h-2)*delta_count(n,edges,terms)+delta_count(n,e3,terms), delta_count(n2,e2,terms)

random.seed(20261023)
def rand_graph(n,m):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allE)
    return allE[:m]

print('=== leaf law: delta = 2*delta(U-z) ? ===')
fails=0; tests=0
for trial in range(12):
    n=random.choice([5,6,7])
    terms=(0,1,2)
    m=random.randint(4,min(2*n-3,10))
    E=rand_graph(n,m)
    deg={v:0 for v in range(n)}
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    leaves=[v for v in range(3,n) if deg[v]==1]
    for z in leaves:
        x=[ (u,v) for (u,v) in E if u==z or v==z][0][1] if False else None
        lhs,rhs=test_leaf(n,E,terms,z)
        tests+=1
        if lhs!=rhs: fails+=1; print('LEAF FAIL n=%d m=%d z=%d lhs=%d rhs=%d'%(n,m,z,lhs,rhs))
print('leaf tests',tests,'fails',fails)

print('=== deg2 law: delta = 2*delta(U-z)+delta(U-z+xy) ? ===')
fails=0; tests=0
for trial in range(14):
    n=random.choice([5,6,7])
    terms=(0,1,2)
    m=random.randint(5,min(2*n-3,10))
    E=rand_graph(n,m)
    deg={v:0 for v in range(n)}; nb={v:[] for v in range(n)}
    for (u,v) in E: deg[u]+=1; deg[v]+=1; nb[u].append(v); nb[v].append(u)
    cand=[v for v in range(3,n) if deg[v]==2]
    for z in cand:
        x,y=nb[z]
        lhs,rhs=test_deg2(n,E,terms,z,x,y)
        tests+=1
        if lhs!=rhs: fails+=1; print('DEG2 FAIL n=%d m=%d z=%d lhs=%d rhs=%d'%(n,m,z,lhs,rhs))
print('deg2 tests',tests,'fails',fails)

print('=== path law: delta(U+P_h(s,t)) = (2^h-2)delta(U)+delta(U+st) ? ===')
fails=0; tests=0
for trial in range(10):
    n=random.choice([5,6])
    terms=(0,1,2)
    m=random.randint(4,min(2*n-4,8))
    E=rand_graph(n,m)
    for h in (2,3):
        for (s,t) in [(0,1),(0,2),(1,2)]:
            lhs,rhs=test_path(n,E,terms,h,s,t)
            tests+=1
            if lhs!=rhs:
                fails+=1
                if fails<6: print('PATH FAIL n=%d m=%d h=%d pair=(%d,%d) lhs=%d rhs=%d'%(n,m,h,s,t,lhs,rhs))
print('path tests',tests,'fails',fails)
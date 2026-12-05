import itertools, random

def labels_of(n, edges, mask):
    par=list(range(n)); comps=n
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None,comps
            par[ru]=rv; comps-=1
    return tuple(find(x) for x in range(n)), comps

def type_of(lab, terms):
    g,a,b=terms
    lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

def delta_count(n, edges, terms):
    m=len(edges); d=0
    for mask in range(1<<m):
        la,_=labels_of(n,edges,mask)
        if la is None: continue
        lb,_=labels_of(n,edges,((1<<m)-1)^mask)
        if lb is None: continue
        ta=type_of(la,terms); tb=type_of(lb,terms)
        if ta=='S' and tb=='I': d+=1
        elif ta=='P' and tb=='T1': d-=1
        elif ta=='P' and tb=='T2': d-=1
        elif ta=='T1' and tb=='T2': d-=1
    return d

def path_graph(n, h, s, t, edges):
    # returns (n2, edges2) adding path s - z1 - ... - (h-1 interior) - t with h edges
    n2=n; cur=s; e2=list(edges); newverts=[]
    for i in range(h-1):
        e2.append((cur,n2)); newverts.append(n2); cur=n2; n2+=1
    e2.append((cur,t))
    return n2, e2

def test_path(n, edges, terms, h):
    n2,e2=path_graph(n,h,terms[0],terms[1],edges)
    L=delta_count(n2,e2,terms)
    D=delta_count(n,e0:=list(edges),terms)
    n3,e3=n,list(edges); e3.append((terms[0],terms[1]))
    R=delta_count(n3,e3,terms)
    return (2**h-2)*D+R, L

def test_deg2(n, edges, terms, z, x, y):
    # remove z and incident edges, add edge x-y
    keep=[(u,v) for (u,v) in edges if u!=z and v!=z]
    # relabel vertices > z down by 1
    def rel(w): return w-1 if w>z else w
    n0=n-1; e0=[(rel(u),rel(v)) for (u,v) in keep]
    t0=tuple(rel(t) for t in terms)
    e1=list(e0); e1.append((rel(x),rel(y)))
    L=delta_count(n,edges,terms)
    A=delta_count(n0,e0,t0); B=delta_count(n0,e1,t0)
    return 2*A+B, L

# base graphs
G1=(6,[(0,3),(1,3),(2,4),(0,4),(1,4),(3,4)],(0,1,2))  # n=6,m=6
G2=(5,[(0,3),(1,3),(2,4),(0,4),(1,4),(3,4)][:6],(0,1,2))  # dummy
tests=[]
# path tests: graph U1 (n=5) build from C4 with terminal g=0,a=1,b=2, vertex 3 and 4
U=(5,[(0,3),(1,3),(2,4),(0,4),(1,4),(3,4)],(0,1,2))
for h in (2,3):
    for pair in [(0,1),(0,2),(1,2)]:
        terms=pair+( (set([0,1,2])-set(pair)).pop(), )
        # need terms ordered (g,a,b): ensure pair = (g,a) for path; keep terms consistent
        terms=(0,1,2)
        pr=test_path(U[0],U[1],terms,h) if False else None
print('placeholder')
print('U delta m=',len(U[1]),'n=',U[0],'delta=',delta_count(*U))
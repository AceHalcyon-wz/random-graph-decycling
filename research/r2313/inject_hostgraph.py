"""Correct test: for a host graph H (edge list), enumerate ALL ordered pairs of forests (R,B)
(subsets, may overlap), classify by terminal connectivity, and test injectivity of the
'last R-transverse edge of the B v-w path' map from bad pairs (cl R=n, cl B=e) to good pairs.
"""
import itertools, sys, random
from collections import defaultdict

def find(par,x):
    while par[x]!=x:
        par[x]=par[par[x]]; x=par[x]
    return x

def is_forest(mask, edges, nverts):
    par=list(range(nverts))
    for k,(i,j) in enumerate(edges):
        if (mask>>k)&1:
            ri,rj=find(par,i),find(par,j)
            if ri==rj: return False
            par[ri]=rj
    return True

def comp_and_class(mask, edges, nverts, terms=(0,1,2)):
    par=list(range(nverts))
    for k,(i,j) in enumerate(edges):
        if (mask>>k)&1:
            ri,rj=find(par,i),find(par,j)
            if ri==rj: raise ValueError
            par[ri]=rj
    u,v,w=terms
    cu,cv,cw=find(par,u),find(par,v),find(par,w)
    uv=cu==cv; vw=cv==cw; uw=cu==cw
    if uv and vw: cl='e'
    elif uv: cl='a'
    elif vw: cl='b'
    elif uw: cl='c'
    else: cl='n'
    return cl, [find(par,x) for x in range(nverts)]

GOOD={('b','a'),('b','c'),('c','n'),('c','a'),('c','c')}

def analyze(H, nverts, verbose=False):
    m=len(H)
    forests=[mask for mask in range(1<<m) if is_forest(mask,H,nverts)]
    info={}
    for mask in forests:
        info[mask]=comp_and_class(mask,H,nverts)
    bad=[]
    goodpairs=set()
    for Rm in forests:
        clR,compR=info[Rm]
        for Bm in forests:
            clB,_=info[Bm]
            if clR=='n' and clB=='e': bad.append((Rm,Bm,compR))
            elif (clR,clB) in GOOD: goodpairs.add((Rm,Bm))
    if not bad: return 0,0,None
    # adjacency for B given Bm: find path v->w
    imgcount=defaultdict(list)
    for (Rm,Bm,compR) in bad:
        # build adj of B
        adj=defaultdict(list)
        for k,(i,j) in enumerate(H):
            if (Bm>>k)&1:
                adj[i].append((j,k)); adj[j].append((i,k))
        # BFS v->w to get path edges
        v,w=1,2
        parent={v:(None,None)}; stack=[v]
        while stack:
            x=stack.pop()
            if x==w: break
            for (y,k) in adj[x]:
                if y not in parent:
                    parent[y]=(x,k); stack.append(y)
        path=[]; cur=w
        while cur!=v:
            px,k=parent[cur]; path.append(k); cur=px
        path.reverse()
        eidx=None
        for k in path:
            i,j=H[k]
            if compR[i]!=compR[j]: eidx=k
        if eidx is None:
            return None  # should not happen
        R2=Rm|(1<<eidx)
        B2=Bm&~(1<<eidx)
        if not is_forest(R2,H,nverts) or not is_forest(B2,H,nverts):
            print("BAD IMAGE",H,Rm,Bm,eidx); return None
        key=(R2,B2)
        imgcount[key].append((Rm,Bm))
    coll={k:v for k,v in imgcount.items() if len(v)>1}
    return len(bad), len(imgcount), coll

def gen_graphs(nverts, mmax):
    pairs=[(i,j) for i in range(nverts) for j in range(i+1,nverts)]
    for m in range(1,mmax+1):
        for combo in itertools.combinations(pairs,m):
            yield list(combo)

if __name__=='__main__':
    nv=int(sys.argv[1]); mmax=int(sys.argv[2])
    tot=0; totbad=0; totcoll=0; worst=None
    for H in gen_graphs(nv,mmax):
        r=analyze(H,nv)
        if r[0] is None: print("FAIL",H); break
        nb,ni,coll=r
        tot+=1; totbad+=nb
        if coll:
            totcoll+=len(coll)
            if worst is None or len(coll)>worst[0]: worst=(len(coll),H,nb,coll)
    print("graphs",tot,"bad",totbad,"collisions",totcoll)
    if worst: print("worst",worst)

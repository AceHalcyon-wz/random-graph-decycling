import itertools, sys
from collections import defaultdict

def find(par,x):
    while par[x]!=x:
        par[x]=par[par[x]]; x=par[x]
    return x

def finfo(mask,edges,nv,terms=(0,1,2)):
    par=list(range(nv))
    for k,(i,j) in enumerate(edges):
        if (mask>>k)&1:
            ri,rj=find(par,i),find(par,j)
            if ri==rj: return None
            par[ri]=rj
    roots=[find(par,v) for v in range(nv)]
    mp={}; comp=[0]*nv
    for v in range(nv):
        if roots[v] not in mp: mp[roots[v]]=len(mp)
        comp[v]=mp[roots[v]]
    u,v,w=terms
    uv=comp[u]==comp[v]; vw=comp[v]==comp[w]; uw=comp[u]==comp[w]
    cl='e' if (uv and vw) else 'a' if uv else 'b' if vw else 'c' if uw else 'n'
    return cl,comp

def path(Bm,edges,terms=(0,1,2)):
    v,w=terms[1],terms[2]
    adj=defaultdict(list)
    for k,(i,j) in enumerate(edges):
        if (Bm>>k)&1:
            adj[i].append((j,k)); adj[j].append((i,k))
    parent={v:(None,None)}; st=[v]
    while st:
        x=st.pop()
        if x==w: break
        for y,k in adj[x]:
            if y not in parent: parent[y]=(x,k); st.append(y)
    out=[]; cur=w
    while cur!=v:
        px,k=parent[cur]; out.append(k); cur=px
    return out[::-1]

def choose(rule, cross, pathorder):
    """cross: list of edge indices along path order; rule: 'last','first','min','max','lastmin'..."""
    if not cross: return None
    if rule=='last': return cross[-1]
    if rule=='first': return cross[0]
    if rule=='min': return min(cross)
    if rule=='max': return max(cross)
    return None

def run(H,nv,rules=('last','first','min','max')):
    m=len(H); F=[]; info={}
    for mask in range(1<<m):
        f=finfo(mask,H,nv)
        if f: F.append(mask); info[mask]=f
    GOOD={('b','a'),('b','c'),('c','n'),('c','a'),('c','c')}
    bad=[(R,B) for R in F for B in F if info[R][0]=='n' and info[B][0]=='e']
    goodcnt=sum(1 for R in F for B in F if (info[R][0],info[B][0]) in GOOD)
    paths={B:path(B,H) for B in F if info[B][0]=='e'}
    out={}
    for rule in rules:
        img=defaultdict(list)
        for (R,B) in bad:
            compR=info[R][1]
            cross=[k for k in paths[B] if compR[H[k][0]]!=compR[H[k][1]]]
            e=choose(rule,cross,paths[B])
            if e is None: img[None].append((R,B)); continue
            R2=R|(1<<e); B2=B&~(1<<e)
            if finfo(R2,H,nv) is None or finfo(B2,H,nv) is None:
                img[('surg',R,B,e)].append(1); continue
            img[(R2,B2)].append((R,B))
        coll={k:v for k,v in img.items() if isinstance(k,tuple) and len(k)==2 and isinstance(k[0],int) and len(v)>1}
        out[rule]=(len(img),len(coll),sum(len(v)-1 for v in coll.values()))
    return len(F),len(bad),goodcnt,out

named={
 'K4': ([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],4),
 'C5': ([(0,1),(1,2),(2,3),(3,4),(4,0)],5),
 'W4': ([(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)],5),
 'K33': ([(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)],6),
 'prism': ([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)],6),
 'C6': ([(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)],6),
 'K5': ([(i,j) for i in range(5) for j in range(i+1,5)],5),
}
for name,(H,nv) in named.items():
    nf,nb,ng,out=run(H,nv)
    print(name,'forests',nf,'bad',nb,'good',ng)
    for rule,(ni,nc,excess) in out.items():
        print('   rule',rule,'images',ni,'collisions',nc,'excess',excess)

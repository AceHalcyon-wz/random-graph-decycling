# -*- coding: utf-8 -*-
"""Degree-level injection certificate for T_c >= 0 (uniform t).

For a host graph H (terminals 0,1,2 = u,v,w), enumerate ordered forest pairs (R,B)
(bitmasks; pairs may share edges). Bad side = {cl R = n}; positive side = {cl R in A, cl B in B},
A={n,b,c}, B={n,a,c}. Build a bipartite graph bad -> positive with structured moves:
  identity, transpose, single-edge transfers along the three B-terminal paths,
  whole-arm transfers from the B-Steiner median.
A maximum matching covering all bad pairs is a constructive certificate of
#bad <= #positive (per graph, all degrees at once; degree is preserved by every move,
so degree-resolved matching can be enforced separately).
"""
import sys, io, json, itertools
from collections import defaultdict, deque
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

def find(p,x):
    while p[x]!=x:
        p[x]=p[p[x]]; x=p[x]
    return x

def finfo(mask,edges,nv,terms=(0,1,2)):
    p=list(range(nv))
    for k,(i,j) in enumerate(edges):
        if (mask>>k)&1:
            ri,rj=find(p,i),find(p,j)
            if ri==rj: return None
            p[ri]=rj
    comp=[find(p,v) for v in range(nv)]
    u,v,w=terms
    uv=comp[u]==comp[v]; vw=comp[v]==comp[w]; uw=comp[u]==comp[w]
    cl='e' if (uv and vw) else 'a' if uv else 'b' if vw else 'c' if uw else 'n'
    return cl,comp

def tree_adj(Bm,edges):
    adj=defaultdict(list)
    for k,(i,j) in enumerate(edges):
        if (Bm>>k)&1:
            adj[i].append((j,k)); adj[j].append((i,k))
    return adj

def bfs(Bm,edges,nv,src):
    adj=tree_adj(Bm,edges)
    d={src:0}; par={src:(None,None)}; q=deque([src])
    while q:
        x=q.popleft()
        for y,k in adj[x]:
            if y not in d:
                d[y]=d[x]+1; par[y]=(x,k); q.append(y)
    return d,par

def path_to(par,src,dst):
    out=[]; cur=dst
    if cur not in par: return None
    while cur!=src:
        px,k=par[cur]; out.append(k); cur=px
    return out[::-1]

def median_of(Bm,edges,nv,terms=(0,1,2)):
    u,v,w=terms
    du,pu=bfs(Bm,edges,nv,u)
    dv,_=bfs(Bm,edges,nv,v); dw,_=bfs(Bm,edges,nv,w)
    best=None; bm=None
    for x in du:
        if x in dv and x in dw:
            s=du[x]+dv[x]+dw[x]
            if best is None or s<best: best=s; bm=x
    return bm

def canon(mask,edges,nv):
    return mask

def moves(R,B,info,H,nv):
    """yield (R2,B2) structured moves that are forests and positive."""
    A={'n','b','c'}; Bs={'n','a','c'}
    out=set()
    if info[R][0] in A and info[B][0] in Bs:
        out.add((R,B))
    if info[B][0] in A and info[R][0] in Bs:
        out.add((B,R))
    # single-edge transfers B -> R along each terminal path
    paths=[]
    for (x,y) in [(0,1),(1,2),(0,2)]:
        d,par=bfs(B,H,nv,x)
        p=path_to(par,x,y)
        if p: paths.append(p)
    compR=info[R][1]
    for p in paths:
        for k in p:
            i,j=H[k]
            if compR[i]!=compR[j]:
                R2=R|(1<<k); B2=B&~(1<<k)
                if info.get(R2) is not None and info.get(B2) is not None:
                    if info[R2][0] in A and info[B2][0] in Bs:
                        out.add((R2,B2))
    # two-edge transfers: choose two edges of B\R, move both to R (degree preserving)
    Bl=[k for k in range(len(H)) if ((B>>k)&1) and not ((R>>k)&1)]
    for a in range(len(Bl)):
        for b in range(a+1,len(Bl)):
            k1,k2=Bl[a],Bl[b]
            R2=R|(1<<k1)|(1<<k2); B2=B&~(1<<k1)&~(1<<k2)
            if info.get(R2) is not None and info.get(B2) is not None:
                if info[R2][0] in A and info[B2][0] in Bs:
                    out.add((R2,B2))
    # three-edge transfers (bounded width 3), degree preserving
    for a in range(len(Bl)):
        for b in range(a+1,len(Bl)):
            for c in range(b+1,len(Bl)):
                k1,k2,k3=Bl[a],Bl[b],Bl[c]
                R2=R|(1<<k1)|(1<<k2)|(1<<k3); B2=B&~(1<<k1)&~(1<<k2)&~(1<<k3)
                if info.get(R2) is not None and info.get(B2) is not None:
                    if info[R2][0] in A and info[B2][0] in Bs:
                        out.add((R2,B2))
    # one-edge replacements with an edge outside R u B (these MIX buckets mu)
    outside=[k for k in range(len(H)) if not (((R>>k)&1) or ((B>>k)&1))]
    Rl=[k for k in range(len(H)) if (R>>k)&1]
    for r in Rl:
        for h in outside:
            R2=(R&~(1<<r))|(1<<h)
            if info.get(R2) is not None and info.get(B) is not None:
                if info[R2][0] in A and info[B][0] in Bs:
                    out.add((R2,B))
    Bl0=[k for k in range(len(H)) if ((B>>k)&1) and not ((R>>k)&1)]
    for b in Bl0:
        for h in outside:
            B2=(B&~(1<<b))|(1<<h)
            if info.get(R) is not None and info.get(B2) is not None:
                if info[R][0] in A and info[B2][0] in Bs:
                    out.add((R,B2))
    # swap one R-edge with one B-edge (mu preserving but changes both sides)
    for r in Rl:
        for b in Bl0:
            R2=(R&~(1<<r))|(1<<b); B2=(B&~(1<<b))|(1<<r)
            if info.get(R2) is not None and info.get(B2) is not None:
                if info[R2][0] in A and info[B2][0] in Bs:
                    out.add((R2,B2))
    # cross replacements: remove one side's edge, insert an outside edge on the other side
    for b in Bl0:
        for h in outside:
            R2=R|(1<<h); B2=B&~(1<<b)
            if info.get(R2) is not None and info.get(B2) is not None:
                if info[R2][0] in A and info[B2][0] in Bs:
                    out.add((R2,B2))
    for r in Rl:
        for h in outside:
            R2=R&~(1<<r); B2=B|(1<<h)
            if info.get(R2) is not None and info.get(B2) is not None:
                if info[R2][0] in A and info[B2][0] in Bs:
                    out.add((R2,B2))
    # two-edge cross replacements
    for a in range(len(Bl0)):
        for b in range(a+1,len(Bl0)):
            b1,b2=Bl0[a],Bl0[b]
            for x in range(len(outside)):
                for y in range(x+1,len(outside)):
                    h1,h2=outside[x],outside[y]
                    R2=R|(1<<h1)|(1<<h2); B2=B&~(1<<b1)&~(1<<b2)
                    if info.get(R2) is not None and info.get(B2) is not None:
                        if info[R2][0] in A and info[B2][0] in Bs:
                            out.add((R2,B2))
    # swap one R-edge/B-edge and replace by two outside edges
    for r in Rl:
        for b in Bl0:
            for x in range(len(outside)):
                for y in range(x+1,len(outside)):
                    h1,h2=outside[x],outside[y]
                    R2=(R&~(1<<r))|(1<<h1); B2=(B&~(1<<b))|(1<<h2)
                    if info.get(R2) is not None and info.get(B2) is not None:
                        if info[R2][0] in A and info[B2][0] in Bs:
                            out.add((R2,B2))
    # whole-arm transfers from the B-median to each terminal
    if info[B][0]=='e':
        m=median_of(B,H,nv)
        if m is not None:
            for y in (0,1,2):
                d,par=bfs(B,H,nv,m)
                p=path_to(par,m,y)
                if not p: continue
                # R-transversal check
                seen=set(); ok=True
                verts=set()
                for k in p:
                    i,j=H[k]; verts.add(i); verts.add(j)
                cs=[compR[x] for x in verts]
                if len(cs)!=len(set(cs)): ok=False
                if ok:
                    R2=R; B2=B
                    for k in p: R2|=1<<k; B2&=~(1<<k)
                    if info.get(R2) is not None and info.get(B2) is not None:
                        if info[R2][0] in A and info[B2][0] in Bs:
                            out.add((R2,B2))
    return out

def certify(H,nv,verbose=False):
    m=len(H); F=[]; info={}
    for mask in range(1<<m):
        f=finfo(mask,H,nv)
        if f is not None:
            F.append(mask); info[mask]=f
    A={'n','b','c'}; Bs={'n','a','c'}
    bad=[(R,B) for R in F for B in F if info[R][0]=='n']
    pos={(R,B) for R in F for B in F if info[R][0] in A and info[B][0] in Bs}
    bad_idx={p:i for i,p in enumerate(bad)}
    pos_idx={p:i for i,p in enumerate(sorted(pos))}
    rows=[]; cols=[]
    deg=defaultdict(list)
    for bi,(R,B) in enumerate(bad):
        deg[R.bit_count()+B.bit_count()].append(bi)
        for im in moves(R,B,info,H,nv):
            if im in pos_idx:
                rows.append(bi); cols.append(pos_idx[im])
    # global matching first
    res={}
    data=np.ones(len(rows),dtype=np.int8)
    M=csr_matrix((data,(rows,cols)),shape=(len(bad),len(pos)))
    mt=maximum_bipartite_matching(M,perm_type='column')
    unmatched=[i for i,x in enumerate(mt) if x<0]
    res['global']={'bad':len(bad),'pos':len(pos),'edges':len(rows),'unmatched':len(unmatched)}
    res['unmatched_examples']=unmatched[:5]
    # degree-resolved matching
    perdeg={}
    for d in sorted(deg):
        bl=deg[d]
        bidx={b:i for i,b in enumerate(bl)}
        rows2=[]; cols2=[]
        for b in bl:
            R,B=bad[b]
            for im in moves(R,B,info,H,nv):
                if im in pos_idx:
                    rows2.append(bidx[b]); cols2.append(pos_idx[im])
        if rows2:
            M2=csr_matrix((np.ones(len(rows2),dtype=np.int8),(rows2,cols2)),shape=(len(bl),len(pos)))
            mt2=maximum_bipartite_matching(M2,perm_type='column')
            um=sum(1 for x in mt2 if x<0)
        else:
            um=len(bl)
        perdeg[d]=(len(bl),um)
    res['per_degree']=perdeg
    res['ok']=(res['global']['unmatched']==0) and all(um==0 for _,um in perdeg.values())
    if verbose and not res['ok']:
        print('  unmatched global',res['global']['unmatched'],'examples',res['unmatched_examples'])
        print('  per degree',perdeg)
    return res

if __name__=='__main__':
    named={
     'K4': ([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],4),
     'C5': ([(0,1),(1,2),(2,3),(3,4),(4,0)],5),
     'W4': ([(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)],5),
     'C6': ([(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)],6),
     'K33': ([(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)],6),
     'prism': ([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)],6),
     'K5': ([(i,j) for i in range(5) for j in range(i+1,5)],5),
     'P4': ([(0,1),(0,3),(2,3)],4),
     'theta222': ([(0,3),(3,1),(0,4),(4,1),(0,5),(5,1)],6),
    }
    for name,(H,nv) in named.items():
        r=certify(H,nv,verbose=True)
        print(name, 'OK' if r['ok'] else 'FAIL', r['global'], 'perdeg', r['per_degree'])

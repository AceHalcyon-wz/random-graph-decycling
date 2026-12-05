# -*- coding: utf-8 -*-
"""Fast degree-resolved injection certificate for Q3 and K6.

Bad = {cl R = n}. Positive = {cl R in A, cl B in B}, A={n,b,c}, B={n,a,c}.
Primary move family (all preserve total rank and both forests):
  identity, transpose, transfers of one B-edge f to R along the three terminal
  B-paths (f must cross R-components), whole-arm transfer from the B-median.
If the primary matching leaves unmatched points, extend those points with the
full elementary family of matching_cert.py and rematch.
"""
import sys, io, json, time
from collections import defaultdict, deque
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

NV = {'Q3': 8, 'K6': 6}
HOST = {
 'Q3': [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],
 'K6': [(i,j) for i in range(6) for j in range(i+1,6)],
}
TERMS = (0,1,2)
ACLS = {0,2,1}   # codes: n=0, c=1, b=2, a=3, e=4 ;  A = {n,b,c}
BCLS = {0,3,1}   # B = {n,a,c}

def find(p,x):
    while p[x]!=x:
        p[x]=p[p[x]]; x=p[x]
    return x

def analyze(H,nv,terms=TERMS):
    m=len(H); N=1<<m
    cls=np.full(N,-1,dtype=np.int8)      # -1 nonforest
    comp=np.full((N,nv),-1,dtype=np.int16)
    rank=np.zeros(N,dtype=np.int8)
    forest=[]
    for mask in range(N):
        p=list(range(nv)); ok=True; r=0
        for k,(i,j) in enumerate(H):
            if (mask>>k)&1:
                ri,rj=find(p,i),find(p,j)
                if ri==rj: ok=False; break
                p[ri]=rj; r+=1
        if not ok: continue
        forest.append(mask); rank[mask]=r
        c=[find(p,v) for v in range(nv)]
        comp[mask]=c
        u,v,w=terms
        uv=c[u]==c[v]; vw=c[v]==c[w]; uw=c[u]==c[w]
        cls[mask]={'e':4,'a':3,'b':2,'c':1,'n':0}[
            'e' if (uv and vw) else 'a' if uv else 'b' if vw else 'c' if uw else 'n']
    return cls,comp,rank,np.array(forest,dtype=np.int32),m

def paths_of(mask,H,nv,edges):
    # BFS in forest mask, returns dict (x,y) -> list of edge indices
    def bfs(src):
        adj=defaultdict(list)
        for k,(i,j) in enumerate(H):
            if (mask>>k)&1:
                adj[i].append((j,k)); adj[j].append((i,k))
        d={src:0}; par={src:(None,None)}; q=deque([src])
        while q:
            x=q.popleft()
            for y,k in adj[x]:
                if y not in d:
                    d[y]=d[x]+1; par[y]=(x,k); q.append(y)
        return d,par
    out={}
    for (x,y) in [(0,1),(1,2),(0,2)]:
        d,par=bfs(x)
        if y not in par: out[(x,y)]=None; continue
        cur=y; pe=[]
        while cur!=x:
            px,k=par[cur]; pe.append(k); cur=px
        out[(x,y)]=pe[::-1]
    return out

def positive_keys(H,nv,cls,comp,rank,forest,m):
    A=[f for f in forest if cls[f] in ACLS]
    Bd=[f for f in forest if cls[f] in BCLS]
    keys=[]
    for R in A:
        keys.append((R*np.int64(1<<m)+Bd).astype(np.int64))
    k=np.concatenate(keys); k.sort()
    return k, len(A), len(Bd)

def build_extra_moves():
    sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
    from matching_cert import moves, finfo
    return moves, finfo

def certify(name):
    H=HOST[name]; nv=NV[name]; t0=time.time()
    cls,comp,rank,forest,m=analyze(H,nv)
    print(name,'forests',len(forest),'%.2fs'%(time.time()-t0),flush=True)
    posk,pA,pB=positive_keys(H,nv,cls,comp,rank,forest,m)
    print(name,'positives',len(posk),'(A,B)=',pA,pB,'%.2fs'%(time.time()-t0),flush=True)
    forest_list=forest.tolist()
    pathcache={f:paths_of(f,H,nv,None) for f in forest_list}
    print(name,'paths cached %.2fs'%(time.time()-t0),flush=True)
    bad_by_deg=defaultdict(list)
    for R in forest_list:
        if cls[R]!=0: continue
        for B in forest_list:
            bad_by_deg[int(rank[R])+int(rank[B])].append((R,B))
    total_bad=sum(len(v) for v in bad_by_deg.values())
    print(name,'bad',total_bad,'degrees',{d:len(v) for d,v in sorted(bad_by_deg.items())},flush=True)
    # primary candidate edges
    perdeg={}; unmatched_all={}
    for d in sorted(bad_by_deg):
        bl=bad_by_deg[d]; rows=[]; cols=[]; cand=[]  # cand per bad: list of keys
        for bi,(R,B) in enumerate(bl):
            seen=set()
            cb=cls[B]; cr=cls[R]
            # identity
            if cb in (0,1,3): seen.add(int(R)*(1<<m)+int(B))
            # transpose
            if cb in (0,2,1): seen.add(int(B)*(1<<m)+int(R))
            # path transfers f: B-edge on a terminal path crossing R-components
            if cb in (2,4):
                pe=pathcache[B]
                for key in [(0,1),(1,2),(0,2)]:
                    p=pe.get(key)
                    if not p: continue
                    for k in p:
                        i,j=H[k]
                        if comp[R][i]!=comp[R][j]:
                            R2=R|(1<<k); B2=B&~(1<<k)
                            if cls[R2] in ACLS and cls[B2] in BCLS:
                                seen.add(int(R2)*(1<<m)+int(B2))
            cand.append(seen)
            for key in seen:
                idx=int(np.searchsorted(posk,key))
                if idx<len(posk) and int(posk[idx])==key:
                    rows.append(bi); cols.append(idx)
        if rows:
            M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(posk)))
            mt=maximum_bipartite_matching(M,perm_type='column')
            um=[i for i,x in enumerate(mt) if x<0]
        else:
            um=list(range(len(bl)))
        perdeg[d]=(len(bl),len(um))
        unmatched_all[d]=[(bl[i][0],bl[i][1]) for i in um]
        print(name,'degree',d,'bad',len(bl),'edges',len(rows),'unmatched',len(um),'%.2fs'%(time.time()-t0),flush=True)
    # extension for unmatched with the full elementary family
    if any(unmatched_all[d] for d in unmatched_all):
        moves,finfo=build_extra_moves()
        info={f:finfo(f,H,nv) for f in forest_list}
        # positive index dict for lookup
        posidx={int(k):i for i,k in enumerate(posk.tolist())}
        for d in sorted(bad_by_deg):
            um=unmatched_all[d]
            if not um: continue
            bl=bad_by_deg[d]; bidx={p:i for i,p in enumerate(bl)}
            rows=[]; cols=[]; ext=0
            # rebuild existing edges for degree d
            for bi,(R,B) in enumerate(bl):
                # identity/transpose/path
                seen=set()
                cb=cls[B]
                if cb in (0,1,3): seen.add(int(R)*(1<<m)+int(B))
                if cb in (0,2,1): seen.add(int(B)*(1<<m)+int(R))
                if cb in (2,4):
                    pe=pathcache[B]
                    for key in [(0,1),(1,2),(0,2)]:
                        p=pe.get(key)
                        if not p: continue
                        for k in p:
                            i,j=H[k]
                            if comp[R][i]!=comp[R][j]:
                                R2=R|(1<<k); B2=B&~(1<<k)
                                if cls[R2] in ACLS and cls[B2] in BCLS:
                                    seen.add(int(R2)*(1<<m)+int(B2))
                for key in seen:
                    j=posidx.get(key)
                    if j is not None: rows.append(bi); cols.append(j)
            for (R,B) in um:
                for (R2,B2) in moves(R,B,info,H,nv):
                    j=posidx.get(int(R2)*(1<<m)+int(B2))
                    if j is not None:
                        rows.append(bidx[(R,B)]); cols.append(j); ext+=1
            M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(posk)))
            mt=maximum_bipartite_matching(M,perm_type='column')
            um2=[i for i,x in enumerate(mt) if x<0]
            perdeg[d]=(len(bl),len(um2))
            print(name,'degree',d,'EXTENDED edges',len(rows),'extra',ext,'unmatched',len(um2),'%.2fs'%(time.time()-t0),flush=True)
    ok=all(um==0 for _,um in perdeg.values())
    out={'graph':name,'nv':nv,'edges_host':m,'forests':len(forest),'bad':total_bad,'pos':int(len(posk)),
         'per_degree':{str(d):[int(a),int(b)] for d,(a,b) in perdeg.items()},'ok':bool(ok)}
    with io.open(r'D:\Users\15272\Desktop\AI4MATH\research\r2313\q3k6_cert_%s.json'%name.lower(),'w',encoding='utf-8',newline='\n') as f:
        json.dump(out,f,indent=1)
    print(name,'OK' if ok else 'FAIL',perdeg,flush=True)
    return out

if __name__=='__main__':
    for nm in sys.argv[1:] or ['Q3','K6']:
        certify(nm)

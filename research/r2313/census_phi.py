import itertools, sys, random, time
from collections import defaultdict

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

def path(Bm,edges,terms=(0,1,2)):
    v,w=terms[1],terms[2]
    adj=defaultdict(list)
    for k,(i,j) in enumerate(edges):
        if (Bm>>k)&1:
            adj[i].append((j,k)); adj[j].append((i,k))
    par={v:(None,None)}; st=[v]
    while st:
        x=st.pop()
        if x==w: break
        for y,k in adj[x]:
            if y not in par: par[y]=(x,k); st.append(y)
    out=[]; cur=w
    while cur!=v:
        px,k=par[cur]; out.append(k); cur=px
    return out[::-1]

def census(H,nv,stats):
    m=len(H); F=[]; info={}
    for mask in range(1<<m):
        f=finfo(mask,H,nv)
        if f is not None: F.append(mask); info[mask]=f
    nrow=[R for R in F if info[R][0]=='n']
    bad=[(R,B) for R in nrow for B in F if info[B][0]=='e']
    A={'n','b','c'}; Bs={'n','a','c'}
    pos=sum(1 for R in F for B in F if info[R][0] in A and info[B][0] in Bs)
    # degree-resolved check: need per-degree; skip here, overall counts
    stats['graphs']+=1; stats['bad']+=len(bad)
    # phi
    img=defaultdict(list); nrow_img=0
    pc={B:path(B,H) for B in F if info[B][0]=='e'}
    ok=True
    for (R,B) in bad:
        compR=info[R][1]; e=None
        for k in pc[B]:
            i,j=H[k]
            if compR[i]!=compR[j]: e=k
        if e is None: ok=False; break
        R2=R|(1<<e); B2=B&~(1<<e)
        f2=finfo(R2,H,nv); g2=finfo(B2,H,nv)
        if f2 is None or g2 is None: ok=False; break
        if f2[0] not in A or g2[0] not in Bs: ok=False; break
        if f2[0]=='n': nrow_img+=1
        img[(R2,B2)].append((R,B))
    if not ok:
        stats['notAUB']+=1; return
    coll=sum(len(v)-1 for v in img.values() if len(v)>1)
    if coll: stats['coll_graphs']+=1; stats['coll_total']+=coll
    if nrow_img: stats['nrowimg_graphs']+=1; stats['nrowimg_total']+=nrow_img
    if coll==0 and nrow_img==0: stats['clean_graphs']+=1
    # compare to positive count
    if len(bad)>pos: stats['BAD_gt_POS']+=1
    return

def gen_graphs(nv,mmax):
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    for m in range(1,mmax+1):
        for combo in itertools.combinations(pairs,m):
            yield list(combo)

if __name__=='__main__':
    nv=int(sys.argv[1]); mmax=int(sys.argv[2]); cap=float(sys.argv[3]) if len(sys.argv)>3 else 240
    stats=defaultdict(int); t0=time.time()
    for H in gen_graphs(nv,mmax):
        if time.time()-t0>cap: print('TIME CAP'); break
        census(H,nv,stats)
    print(dict(stats))

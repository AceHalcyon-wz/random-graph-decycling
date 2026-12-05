# -*- coding: utf-8 -*-
# r1947_edge.py : exact edge-tower identities at s=k-1 (j=1): two types + verification
import sys,json,math,time
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
src=open('research/r1930_olap.py',encoding='utf-8').read().split("if __name__=='__main__':")[0]
g={}
exec(src,g)
Rng=g['Rng']; sample_dregular=g['sample_dregular']; scan_dregular=None
bc=int.bit_count

def components_stats(A,adj):
    # returns list of (v_count, e_twice) for each component of induced subgraph G[A]
    rem=A; out=[]
    while rem:
        lb=rem&(-rem); v=lb.bit_length()-1
        rem^=lb; comp=1; degsum=0; st=[v]
        while st:
            x=st.pop(); degsum+=bc(adj[x]&A)
            w=adj[x]&rem
            while w:
                l2=w&(-w); u=l2.bit_length()-1; w^=l2
                rem^=1<<u; comp+=1; st.append(u)
        out.append((comp,degsum))
    return out

def is_pf(A,adj):
    for comp,degsum in components_stats(A,adj):
        if degsum!=2*comp: return False
    return True

def pf_list(n,d,k,edges):
    # reuse scan_pf to enumerate pf sets of size k
    return scan_pf(n,d,edges,k)

def scan_pf(n,d,edges,k):
    adj=[0]*n
    for a,b in edges: adj[a]|=1<<b; adj[b]|=1<<a
    m=n-k
    pfm=[]; X_raw=0
    stack=[(0,0,0)]
    FULL=(1<<n)-1
    while stack:
        start,chosen,cnt=stack.pop()
        if cnt==m:
            X_raw+=1
            A=FULL^chosen
            ok=True
            for comp,degsum in components_stats(A,adj):
                if degsum!=2*comp: ok=False;break
            if ok: pfm.append(A)
            continue
        need=m-cnt
        for v in range(start,n-need+1):
            if chosen&adj[v]: continue
            stack.append((v+1,chosen|(1<<v),cnt+1))
    return X_raw,pfm,adj

def run(n,d,G,seed,swaps,target=1.0):
    rng=Rng(seed)
    k=n*d//(2*d-2)
    kp=k-1
    Xs_k=[]; Nk1=[]; idA=[]; idB=[]; tstats=[]; kinds={}
    t0=time.time(); done=0
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        Xraw,pf,adj=scan_pf(n,d,e,k)
        Xs_k.append(len(pf))
        # pairs at s=k-1 (ordered)
        cnt=0; blk={}
        for A in pf:
            for B in pf:
                s=k-(A^B).bit_count()//2
                if s!=k-1: continue
                cnt+=1
                S=A&B
                # a = A\S, b = B\S single vertices
                pa=A&~S; pb=B&~S
                a=pa.bit_length()-1; b=pb.bit_length()-1
                da=bc(adj[a]&S); db=bc(adj[b]&S)
                sp=is_pf(S,adj)
                key=(da,db,sp)
                blk[key]=blk.get(key,0)+1
                kinds[key]=kinds.get(key,0)+1
        Nk1.append(cnt)
        # identity side: enumerate pf sets of size k-1, t_S
        _,pfl,adj2=scan_pf(n,d,e,kp)
        FULL=(1<<n)-1
        idv=0; tlist=[]
        for S in pfl:
            t=0
            outside=FULL^S
            while outside:
                lb=outside&(-outside); v=lb.bit_length()-1; outside^=lb
                if bc(adj[v]&S)==1: t+=1
            tlist.append(t); idv+=t*(t-1)
        idA.append(idv); tstats.append((len(pfl),sum(tlist),max(tlist) if tlist else 0))
        done+=1
    G2=len(Xs_k); EX=sum(Xs_k)/G2; EXp=sum(tstats[i][0] for i in range(G2))/G2
    r=dict(n=n,d=d,k=k,G=G2,EX=EX,EXpm1=EXp,
           MN=sum(Nk1)/G2/(EX*EX), Mid=sum(idA)/G2/(EX*EX),
           kinds={str(k_):v for k_,v in kinds.items()},
           tmean=sum(tstats[i][1] for i in range(G2))/G2/EXp if EXp>0 else None,
           tmax=max(tstats[i][2] for i in range(G2)),
           secs=time.time()-t0,seed=seed)
    print('n=%2d d=%d k=%2d G=%3d EX=%8.2f EX(k-1)=%8.2f  M_{k-1}=%.5f  identity=%.5f  tmean=%.3f tmax=%d  %.1fs'%(
        n,d,k,G2,EX,EXp,r['MN'],r['Mid'],r['tmean'] or -1,r['tmax'],r['secs']))
    print('   kinds (da,db,is_pf(S)):',r['kinds'])
    return r

if __name__=='__main__':
    out=[]
    jobs=[(12,4,400,91012,500),(15,4,300,91015,500),(18,4,200,91018,500),(21,4,120,91021,500),(24,4,60,91024,500),(16,3,400,61016,500),(20,3,200,61020,500),(24,3,60,61024,500)]
    for (n,d,G,sd,sw) in jobs:
        out.append(run(n,d,G,sd,sw))
    json.dump(out,open('logs/r1947_edge.json','w'),indent=1)

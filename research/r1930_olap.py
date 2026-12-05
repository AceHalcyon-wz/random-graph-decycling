# -*- coding: utf-8 -*-
# r1930_olap.py : overlap-resolved pf second moment (fixed-G enumeration, pf family)
# accumulates N_s = #{(A,A') pf : |A n A'| = s} per graph; M_s = E_G[N_s]/(E_G X)^2 ; w_s = HG overlap mass
import json,sys,time
from math import comb
sys.stdout.reconfigure(encoding='utf-8')

class Rng:
    def __init__(self,seed): self.s=(seed & 0xFFFFFFFF) or 1
    def next(self):
        x=self.s
        x^=(x<<13)&0xFFFFFFFF; x^=x>>17; x^=(x<<5)&0xFFFFFFFF
        self.s=x; return x
    def below(self,k): return self.next()%k

def sample_dregular(n,d,rng,swaps):
    stubs=list(range(n))*d
    edges=None
    for _ in range(300):
        perm=stubs[:]
        for i in range(len(perm)-1,0,-1):
            j=rng.below(i+1); perm[i],perm[j]=perm[j],perm[i]
        ok=True; es=[]; used=set()
        for i in range(0,len(perm),2):
            a,b=perm[i],perm[i+1]
            if a==b: ok=False; break
            key=(min(a,b),max(a,b))
            if key in used: ok=False; break
            used.add(key); es.append(key)
        if ok: edges=es; break
    if edges is None: return None
    m=len(edges); eset=set(edges)
    for _ in range(swaps):
        i=rng.below(m); j=rng.below(m)
        if i==j: continue
        (a,b)=edges[i]; (cc,dd)=edges[j]
        if len({a,b,cc,dd})<4: continue
        n1=(min(a,cc),max(a,cc)); n2=(min(b,dd),max(b,dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i]=n1; edges[j]=n2; eset.add(n1); eset.add(n2)
    return edges

def scan_pf(n,d,edges,k):
    adj=[0]*n
    for a,b in edges: adj[a]|=1<<b; adj[b]|=1<<a
    m=n-k; bc=int.bit_count; FULL=(1<<n)-1
    pfm=[]; X_raw=0
    stack=[(0,0,0)]
    while stack:
        start,chosen,cnt=stack.pop()
        if cnt==m:
            X_raw+=1
            A=FULL^chosen
            rem=A; ok=True
            while rem:
                lb=rem&(-rem); v=lb.bit_length()-1
                rem^=lb; comp=1; degsum=0
                st=[v]
                while st:
                    x=st.pop()
                    degsum+=bc(adj[x]&A)
                    w=adj[x]&rem
                    while w:
                        l2=w&(-w); u=l2.bit_length()-1; w^=l2
                        rem^=1<<u; comp+=1; st.append(u)
                if degsum!=2*comp:
                    ok=False; break
            if ok: pfm.append(A)
            continue
        need=m-cnt
        for v in range(start,n-need+1):
            if chosen&adj[v]: continue
            stack.append((v+1,chosen|(1<<v),cnt+1))
    return X_raw,pfm

def pair_hist(masks,k):
    nm=len(masks); bc=int.bit_count
    hist={}
    for i in range(nm):
        a=masks[i]
        for j in range(nm):
            s=k-(a^masks[j]).bit_count()//2
            hist[s]=hist.get(s,0)+1
    return hist

def run(n,d,G,seed,swaps,outjson):
    rng=Rng(seed)
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    m=n-k
    rows=[]; agg={}; Xs=[]; t0=time.time()
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        X_raw,pfm=scan_pf(n,d,e,k)
        h=pair_hist(pfm,k)
        Xs.append(len(pfm))
        for s,c in h.items(): agg[s]=agg.get(s,0)+c
        pk=max((c for c in h.values()),default=0)
        rows.append(dict(gi=gi,X_raw=X_raw,X_pf=len(pfm),support=len(h),peak_hist=pk))
    G2=len(rows); EX=sum(Xs)/max(1,G2)
    M={s:agg[s]/(G2*EX*EX) for s in agg}
    w={}
    for s in range(max(0,2*k-n),min(k,2*k)+1):
        w[s]=comb(k,s)*comb(n-k,k-s)/comb(n,k)
    tot=sum(M[s] for s in M); sw=sum(w[s] for s in w)
    ratio=tot
    p={s:M[s]/w[s] for s in M if s in w and w[s]>0}
    res=dict(n=n,d=d,k=k,b=m,G=G2,EX=EX,Xs=Xs,rows=rows,
             M=M,w=w,p=p,ratio=ratio,sum_w=sw,
             secs=time.time()-t0,seed=seed,swaps=swaps)
    print('n=%2d d=%d G=%2d k=%2d b=%2d EX=%9.2f ratio=%.6f 1/sqrt(n)=%.6f  %.1fs'%(
        n,d,G2,k,m,EX,ratio,1.0/(n**0.5),res['secs']))
    if outjson:
        old=[]
        try: old=json.load(open(outjson))
        except Exception: old=[]
        if isinstance(old,dict): old=[old]
        old.append(res); json.dump(old,open(outjson,'w'))
    return res

if __name__=='__main__':
    jobs=[]
    for n in (24,30,36,42):
        jobs.append((n,4,8 if n<=30 else (4 if n<=36 else 3),1000+n,600))
    for n in (24,32,40):
        jobs.append((n,3,6 if n<=32 else 4,2000+n,600))
    out=r'D:/Users/15272/Desktop/AI4MATH/logs/r1930_olap.json'
    for (n,d,G,seed,sw) in jobs:
        run(n,d,G,seed,sw,out)
    print('ALL DONE')

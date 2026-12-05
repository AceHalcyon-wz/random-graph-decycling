# -*- coding: utf-8 -*-
# r1930b_olap2.py : per-graph overlap-resolved ratio_G = sum_s N_s(G)/X(G)^2 (self-normalized)
import json,sys,time
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
# now Rng, sample_dregular, scan_pf defined

def scan_raw(n,d,edges,k,cap=4000):
    adj=[0]*n
    for a,b in edges: adj[a]|=1<<b; adj[b]|=1<<a
    m=n-k; bc=int.bit_count; FULL=(1<<n)-1
    out=[]; stack=[(0,0,0)]
    while stack:
        start,chosen,cnt=stack.pop()
        if cnt==m:
            out.append(FULL^chosen)
            continue
        need=m-cnt
        for v in range(start,n-need+1):
            if chosen&adj[v]: continue
            stack.append((v+1,chosen|(1<<v),cnt+1))
    return out

def hist(masks,k,cap=None):
    nm=len(masks); bc=int.bit_count
    if cap and nm>cap:
        import random
        rnd=random.Random(12345)
        idx=rnd.sample(range(nm),cap)
        sub=[masks[i] for i in idx]; scale=(nm/cap)**2
    else:
        sub=masks; scale=1.0
    h={}
    for i in range(len(sub)):
        a=sub[i]
        for j in range(len(sub)):
            s=k-(a^sub[j]).bit_count()//2
            h[s]=h.get(s,0)+1
    if scale!=1.0: h={s:v*scale for s,v in h.items()}
    return h

def run2(n,d,G,seed,swaps,family):
    rng=Rng(seed)
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    rows=[]; t0=time.time()
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        masks=pfm if family=='pf' else scan_raw(n,d,e,k)
        X=len(masks)
        if X==0: continue
        h=hist(masks,k,cap=None if family=='pf' else 3000)
        M={s:c/(X*X) for s,c in h.items()}
        rows.append(dict(gi=gi,X=X,X_raw=Xr,sum_ratio=sum(M.values()),M=M))
    G2=len(rows)
    EX=sum(r['X'] for r in rows)/G2
    ratio=[r['sum_ratio'] for r in rows]
    mu=sum(ratio)/len(ratio)
    sd=(sum((x-mu)**2 for x in ratio)/(len(ratio)-1))**0.5 if len(ratio)>1 else 0.0
    # averaged profile
    prof={}
    for r in rows:
        for s,v in r['M'].items(): prof[s]=prof.get(s,0.0)+v/G2
    w={}
    for s in range(max(0,2*k-n),min(k,2*k)+1):
        w[s]=comb(k,s)*comb(n-k,k-s)/comb(n,k)
    out=dict(n=n,d=d,k=k,family=family,G=G2,EX=EX,ratio_mean=mu,ratio_sem=sd/(G2**0.5),
             ratio_sd=sd,prof=prof,w=w,per_graph=ratio,secs=time.time()-t0)
    print('%s n=%2d d=%d G=%2d k=%2d EX=%9.2f ratio=%.6f +- %.6f  %.1fs'%(
        family,n,d,G2,k,EX,mu,out['ratio_sem'],out['secs']))
    return out

if __name__=='__main__':
    out=[]
    for (n,G) in ((24,24),(30,20),(36,12),(42,8)):
        out.append(run2(n,4,G,1000+n,600,'pf'))
    out.append(run2(24,4,12,777,600,'raw'))
    out.append(run2(30,4,6,778,600,'raw'))
    for (n,G) in ((24,12),(28,8)):
        out.append(run2(n,3,G,2000+n,600,'pf'))
    json.dump(out,open(r'D:/Users/15272/Desktop/AI4MATH/logs/r1930b_olap2.json','w'))
    print('ALL DONE')

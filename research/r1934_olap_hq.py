# -*- coding: utf-8 -*-
# r1934_olap_hq.py : high-statistics pf overlap profile (d=4 main, d=3 contrast)
import json,sys,time,random
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])

def hist(masks,k):
    nm=len(masks); bc=int.bit_count
    h={}
    for i in range(nm):
        a=masks[i]
        for j in range(nm):
            s=k-(a^masks[j]).bit_count()//2
            h[s]=h.get(s,0)+1
    return h

def job(n,d,G,seed,swaps,outjson=None,save=True):
    rng=Rng(seed)
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    t0=time.time(); Xs=[]; aggs={}; per=[]
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        X=len(pfm); Xs.append(X)
        h=hist(pfm,k)
        for s,c in h.items(): aggs.setdefault(s,[]).append(c)
        per.append((X,{s:c for s,c in h.items()}))
    G2=len(Xs); EX=sum(Xs)/G2
    EX2=sum(x*x for x in Xs)/G2
    ratio=EX2/(EX*EX)
    w={}
    for s in range(max(0,2*k-n),min(k,2*k)+1):
        w[s]=comb(k,s)*comb(n-k,k-s)/comb(n,k)
    M={s:sum(v)/G2/(EX*EX) for s,v in aggs.items()}
    # bootstrap over graphs for ratio and for channel sums
    rnd=random.Random(7); bs=[]
    for _ in range(300):
        idx=[rnd.randrange(G2) for _ in range(G2)]
        xs=[Xs[i] for i in idx]
        bs.append(sum(x*x for x in xs)/len(xs)/((sum(xs)/len(xs))**2))
    bs.sort(); sem=(bs[int(0.84*len(bs))]-bs[int(0.16*len(bs))])/2
    mu=sum(s*w[s] for s in w); sd=(sum((s-mu)**2*w[s] for s in w))**0.5
    ch=dict(diag=M.get(k,0.0)-w.get(k,0.0),
            neardiag=sum(M.get(s,0.0)-w.get(s,0.0) for s in range(k-4,k)),
            core=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)<=2*sd and s<k-4),
            far=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)>2*sd and s<k-4))
    out=dict(n=n,d=d,k=k,G=G2,EX=EX,EX2=EX2,ratio=ratio,sem=sem,ch=ch,mu=mu,sd=sd,
             M={str(s):v for s,v in M.items()},w={str(s):v for s,v in w.items()},
             Xs=Xs if save else None,secs=time.time()-t0,seed=seed)
    print('n=%2d d=%d G=%4d k=%2d EX=%9.2f ratio=%.6f+-%.6f (r-1)sqrt(n)=%+.4f %5.0fs'%(
        n,d,G2,k,EX,ratio,sem,(ratio-1)*n**0.5,out['secs']))
    print('    ch: diag %+.5f neardiag %+.5f core %+.5f far %+.5f sum %+.5f (mu %.2f sd %.2f)'%(
        ch['diag'],ch['neardiag'],ch['core'],ch['far'],sum(ch.values()),mu,sd))
    if outjson:
        old=[]
        try: old=json.load(open(outjson))
        except Exception: old=[]
        old.append(out); json.dump(old,open(outjson,'w'))
    return out

if __name__=='__main__':
    OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json'
    for (n,d,G,seed) in ((12,4,3000,41012),(15,4,2500,41015),(18,4,2000,41018),
                         (21,4,1500,41021),(24,4,1200,41024),(30,4,700,41030),(36,4,300,41036),
                         (12,3,2000,51012),(16,3,1200,51016),(20,3,800,51020)):
        job(n,d,G,seed,500,OUT)
    print('ALL DONE')

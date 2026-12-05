# -*- coding: utf-8 -*-
# r1932_olap3.py : precise pf overlap profile with decoupled EX normalization
# ratio = sum_s mean_{Gp}(N_s) / (mean_{Gx} X)^2 ; bootstrap over Gp graphs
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

def job(n,d,Gp,Gx,seed,swaps):
    rng=Rng(seed)
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    t0=time.time(); Xs=[]; hs=[]; nfail=0
    for gi in range(Gp):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: nfail+=1; continue
        Xr,pfm=scan_pf(n,d,e,k)
        Xs.append(len(pfm)); hs.append(hist(pfm,k))
    for gi in range(Gp,Gx):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: nfail+=1; continue
        Xr,pfm=scan_pf(n,d,e,k)
        Xs.append(len(pfm))
    Gp2=len(hs); EX=sum(Xs)/len(Xs)
    w={}
    for s in range(max(0,2*k-n),min(k,2*k)+1):
        w[s]=comb(k,s)*comb(n-k,k-s)/comb(n,k)
    def ratio_of(idx):
        agg={}
        for i in idx:
            for s,c in hs[i].items(): agg[s]=agg.get(s,0)+c
        M={s:agg[s]/(len(idx)*EX*EX) for s in agg}
        return M
    M=ratio_of(range(Gp2))
    mud=sum(M.values())
    # bootstrap
    rnd=random.Random(99); bs=[]
    for _ in range(200):
        idx=[rnd.randrange(Gp2) for _ in range(Gp2)]
        bs.append(sum(ratio_of(idx).values()))
    bs.sort(); sem=(bs[170]-bs[30])/2.0
    mu=sum(s*w[s] for s in w); var=sum((s-mu)**2*w[s] for s in w); sd=var**0.5
    diag=M.get(k,0.0)-w.get(k,0.0)
    neardiag=sum(M.get(s,0.0)-w.get(s,0.0) for s in range(k-4,k))
    core=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)<=2*sd and s<k-4)
    far=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)>2*sd and s<k-4)
    out=dict(n=n,d=d,k=k,Gp=Gp2,Gx=len(Xs),EX=EX,ratio=mud,ratio_sem=sem,
             diag=diag,neardiag=neardiag,core=core,far=far,
             M=M,w={str(s):v for s,v in w.items()},Xs=Xs,
             secs=time.time()-t0,seed=seed)
    print('n=%2d d=%d Gp=%2d Gx=%3d k=%2d EX=%9.2f ratio=%.6f+-%.6f (ratio-1)sqrt(n)=%.4f'%(
        n,d,Gp2,len(Xs),k,EX,mud,sem,(mud-1)*n**0.5))
    print('    channels: diag %+.5f neardiag %+.5f core %+.5f far %+.5f  (mu=%.2f sd=%.2f)  %.0fs'%(
        diag,neardiag,core,far,mu,sd,out['secs']))
    return out

if __name__=='__main__':
    res=[]
    res.append(job(24,4,40,600,1124,600))
    res.append(job(30,4,30,300,1130,600))
    res.append(job(36,4,20,150,1136,600))
    res.append(job(24,3,16,120,2124,600))
    json.dump(res,open(r'D:/Users/15272/Desktop/AI4MATH/logs/r1932_olap3.json','w'))
    print('ALL DONE')

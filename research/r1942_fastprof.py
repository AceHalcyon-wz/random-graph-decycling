# -*- coding: utf-8 -*-
# r1942_fastprof.py : large-n pf overlap profiles with capped pair sampling (unbiased M_s, fast for EX big)
import json,sys,time,random
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1934_olap_hq.py',encoding='utf-8').read()
exec(src.split("if __name__=='__main__':")[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1942_fastprof.json'
PAIRCAP=400000

def hist_cap(masks,k,rng,cap=PAIRCAP):
    nm=len(masks); bc=int.bit_count
    if nm<=1: return {},nm
    if nm*nm<=cap:
        h={}
        for i in range(nm):
            a=masks[i]
            for j in range(nm):
                s=k-(a^masks[j]).bit_count()//2
                h[s]=h.get(s,0)+1
        return h,nm*nm
    h={}
    for _ in range(cap):
        i=rng.randrange(nm); j=rng.randrange(nm)
        s=k-(masks[i]^masks[j]).bit_count()//2
        h[s]=h.get(s,0)+1
    return h,cap

def job2(n,d,G,seed,swaps,outjson=OUT,save=False):
    rng=Rng(seed); rnd=random.Random(seed+5)
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    t0=time.time(); Xs=[]; aggs={}; tots={}
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        X=len(pfm); Xs.append(X)
        h,mX=hist_cap(pfm,k,rnd)
        for s,c in h.items():
            aggs[s]=aggs.get(s,0)+c/mX
        tots[gi]=X
    G2=len(Xs); EX=sum(Xs)/G2; EX2=sum(x*x for x in Xs)/G2; ratio=EX2/(EX*EX)
    w={s:comb(k,s)*comb(n-k,k-s)/comb(n,k) for s in range(max(0,2*k-n),min(k,2*k)+1)}
    M={s:v/G2/(EX*EX) for s,v in aggs.items()}
    rnd2=random.Random(7); bs=[]
    for _ in range(300):
        idx=[rnd2.randrange(G2) for _ in range(G2)]
        xs=[Xs[i] for i in idx]; m=sum(xs)/len(xs)
        bs.append(sum(x*x for x in xs)/len(xs)/(m*m))
    bs.sort(); sem=(bs[int(0.84*len(bs))]-bs[int(0.16*len(bs))])/2
    mu=sum(s*w[s] for s in w); sd=(sum((s-mu)**2*w[s] for s in w))**0.5
    ch=dict(diag=M.get(k,0.0)-w.get(k,0.0),
            neardiag=sum(M.get(s,0.0)-w.get(s,0.0) for s in range(k-4,k)),
            core=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)<=2*sd and s<k-4),
            far=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)>2*sd and s<k-4))
    out=dict(n=n,d=d,k=k,G=G2,EX=EX,EX2=EX2,ratio=ratio,sem=sem,ch=ch,mu=mu,sd=sd,
             M={str(s):v for s,v in M.items()},w={str(s):v for s,v in w.items()},
             secs=time.time()-t0,seed=seed,cap=PAIRCAP)
    print('n=%2d d=%d G=%4d k=%2d EX=%9.2f ratio=%.6f+-%.6f sumM=%.5f (r-1)sqrt(n)=%+.4f %5.0fs'%(
        n,d,G2,k,EX,ratio,sem,sum(M.values()),(ratio-1)*n**0.5,out['secs']))
    print('    ch: diag %+.5f neardiag %+.5f core %+.5f far %+.5f sum %+.5f (mu %.2f sd %.2f)'%(
        ch['diag'],ch['neardiag'],ch['core'],ch['far'],sum(ch.values()),mu,sd))
    for s in sorted(M):
        if w.get(s,0)>0.004: print('      s=%3d w=%.5f M=%.5f p=%8.4f contrib=%+.5f'%(s,w[s],M[s],M[s]/w[s],M[s]-w[s]))
    if outjson:
        arr=[]
        try: arr=json.load(open(outjson,encoding='utf-8'))
        except Exception: arr=[]
        arr.append(out); json.dump(arr,open(outjson,'w',encoding='utf-8'))
    return out

pts=[(42,4,120,41042),(45,4,80,41045),(28,3,60,61028),(32,3,40,61032)]
for (n,d,G,seed) in pts:
    t=time.time()
    try: job2(n,d,G,seed,500)
    except Exception as ex: print('FAIL',n,d,repr(ex),flush=True)
    print('   point done in %.0fs'%(time.time()-t),flush=True)
print('ALL DONE')

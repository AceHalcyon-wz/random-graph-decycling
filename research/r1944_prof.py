# -*- coding: utf-8 -*-
# r1944_prof.py : single-point (or few) pf profile with capped pair sampling; args: n,d,G,seed[;n,d,G,seed...]
import json,sys,time,random
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1934_olap_hq.py',encoding='utf-8').read()
exec(src.split("if __name__=='__main__':")[0])
PAIRCAP=400000
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1944_prof.json'

def hist_cap(masks,k,rnd,cap=PAIRCAP):
    nm=len(masks); bc=int.bit_count
    if nm<=1: return {},1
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
        i=rnd.randrange(nm); j=rnd.randrange(nm)
        s=k-(masks[i]^masks[j]).bit_count()//2
        h[s]=h.get(s,0)+1
    return h,cap

def job2(n,d,G,seed,swaps=500):
    rng=Rng(seed); rnd=random.Random(seed+5)
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    t0=time.time(); Xs=[]; aggs={}
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        X=len(pfm); Xs.append(X)
        h,mX=hist_cap(pfm,k,rnd)
        for s,c in h.items(): aggs[s]=aggs.get(s,0)+c/mX
    G2=len(Xs); EX=sum(Xs)/G2; EX2=sum(x*x for x in Xs)/G2; ratio=EX2/(EX*EX)
    w={s:comb(k,s)*comb(n-k,k-s)/comb(n,k) for s in range(max(0,2*k-n),min(k,2*k)+1)}
    M={s:v/G2/(EX*EX) for s,v in aggs.items()}
    rnd2=random.Random(7); bs=[]
    for _ in range(300):
        idx=[rnd2.randrange(G2) for _ in range(G2)]
        xs=[Xs[i] for i in idx]; mm=sum(xs)/len(xs)
        bs.append(sum(x*x for x in xs)/len(xs)/(mm*mm) if mm>0 else 0)
    bs.sort(); sem=(bs[int(0.84*len(bs))]-bs[int(0.16*len(bs))])/2
    mu=sum(s*w[s] for s in w); sd=(sum((s-mu)**2*w[s] for s in w))**0.5
    ch=dict(diag=M.get(k,0.0)-w.get(k,0.0),
            neardiag=sum(M.get(s,0.0)-w.get(s,0.0) for s in range(k-4,k)),
            core=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)<=2*sd and s<k-4),
            far=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)>2*sd and s<k-4))
    ss=[s for s in sorted(M) if w[s]>0.02]
    tr=min(ss,key=lambda s:M[s]/w[s]) if ss else None
    out=dict(n=n,d=d,k=k,G=G2,EX=EX,EX2=EX2,ratio=ratio,sem=sem,ch=ch,mu=mu,sd=sd,
             M={str(s):v for s,v in M.items()},w={str(s):v for s,v in w.items()},
             trough=(M[tr]/w[tr] if tr is not None else None),trough_s=tr,
             secs=time.time()-t0,seed=seed,cap=PAIRCAP)
    print('n=%2d d=%d G=%4d k=%2d EX=%9.2f ratio=%.6f+-%.6f sumM=%.5f trough=%s@%s %5.0fs'%(
        n,d,G2,k,EX,ratio,sem,sum(M.values()),
        ('%.4f'%out['trough']) if tr is not None else '-',tr,out['secs']),flush=True)
    print('    ch: diag %+.5f neardiag %+.5f core %+.5f far %+.5f sum %+.5f'%(
        ch['diag'],ch['neardiag'],ch['core'],ch['far'],sum(ch.values())),flush=True)
    arr=[]
    try: arr=json.load(open(OUT,encoding='utf-8'))
    except Exception: arr=[]
    arr.append(out); json.dump(arr,open(OUT,'w',encoding='utf-8'))
    return out

for arg in sys.argv[1:]:
    n,d,G,seed=[int(x) for x in arg.split(',')]
    t=time.time()
    try: job2(n,d,G,seed)
    except Exception as ex: print('FAIL',n,d,repr(ex),flush=True)
    print('   point done in %.0fs'%(time.time()-t),flush=True)
print('ALL DONE')

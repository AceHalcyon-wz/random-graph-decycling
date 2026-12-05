# -*- coding: utf-8 -*-
# r1945_prof.py : fixed-normalization capped overlap profile (N_s estimated with nm^2/P scaling)
import json,sys,time,random
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1934_olap_hq.py',encoding='utf-8').read()
exec(src.split("if __name__=='__main__':")[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1945_prof.json'

def hist_cap(masks,k,rnd,cap):
    nm=len(masks)
    if nm<=1: return {},0
    if nm*nm<=cap:
        h={}
        for i in range(nm):
            a=masks[i]
            for j in range(nm):
                s=k-(a^masks[j]).bit_count()//2
                h[s]=h.get(s,0)+1
        return h,1.0
    h={}
    for _ in range(int(cap)):
        i=rnd.randrange(nm); j=rnd.randrange(nm)
        s=k-(masks[i]^masks[j]).bit_count()//2
        h[s]=h.get(s,0)+1
    return h,nm*nm/float(cap)

def job5(n,d,G,seed,cap,swaps=500):
    rng=Rng(seed); rnd=random.Random(seed+5)
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    t0=time.time(); Xs=[]; aggs={}
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        X=len(pfm); Xs.append(X)
        h,sc=hist_cap(pfm,k,rnd,cap)
        for s,c in h.items(): aggs[s]=aggs.get(s,0)+c*sc
    G2=len(Xs); EX=sum(Xs)/G2; EX2=sum(x*x for x in Xs)/G2; ratio=EX2/(EX*EX)
    w={s:comb(k,s)*comb(n-k,k-s)/comb(n,k) for s in range(max(0,2*k-n),min(k,2*k)+1)}
    M={s:v/G2/(EX*EX) for s,v in aggs.items()}
    sumM=sum(M.values())
    mu=sum(s*w[s] for s in w); sd=(sum((s-mu)**2*w[s] for s in w))**.5
    # bins with w>0.02
    cand=[s for s in M if w.get(s,0)>0.02]
    trough=min(cand,key=lambda s:M[s]/w[s]); pmin=M[trough]/w[trough]
    ch=dict(diag=0.0,neardiag=0.0,core=0.0,far=0.0)
    for s,v in M.items():
        c=v-w[s]
        if s==k: ch['diag']+=c
        elif s>=k-4: ch['neardiag']+=c
        elif abs(s-mu)<=2*sd and s<k-4: ch['core']+=c
        else: ch['far']+=c
    rnd2=random.Random(7); bs=[]
    for _ in range(300):
        idx=[rnd2.randrange(G2) for _ in range(G2)]
        xs=[Xs[i] for i in idx]; mm=sum(xs)/len(xs)
        bs.append(sum(x*x for x in xs)/len(xs)/(mm*mm) if mm>0 else 0.0)
    bs.sort(); sem=(bs[int(0.84*len(bs))]-bs[int(0.16*len(bs))])/2
    rec=dict(n=n,d=d,k=k,cap=cap,G=G2,EX=EX,EX2=EX2,ratio=ratio,sem=sem,sumM=sumM,
             trough=int(trough),pmin=pmin,mu=mu,sd=sd,ch=ch,secs=time.time()-t0,seed=seed,
             prof={str(s):[w.get(s,0),M[s],M[s]-w.get(s,0)] for s in sorted(M)})
    print('n=%2d d=%d k=%2d G=%3d cap=%9.0f EX=%9.3f ratio=%.6f+-%.6f sumM=%.5f trough=%.4f@%d'%(
        n,d,k,G2,cap,EX,ratio,sem,sumM,pmin,trough),flush=True)
    print('    ch: diag %+.5f neardiag %+.5f core %+.5f far %+.5f sum %+.5f  %4.0fs'%(
        ch['diag'],ch['neardiag'],ch['core'],ch['far'],sum(ch.values()),rec['secs']),flush=True)
    arr=[]
    try: arr=json.load(open(OUT,encoding='utf-8'))
    except Exception: arr=[]
    arr.append(rec); json.dump(arr,open(OUT,'w',encoding='utf-8'))
    return rec

pts=[(36,4,150,73036,1e9),(39,4,60,73039,1e9),(42,4,40,73042,1500000)]
for (n,d,G,seed,cap) in pts:
    try: job5(n,d,G,seed,cap)
    except Exception as ex: print('FAIL',n,d,repr(ex),flush=True)
print('ALL DONE')

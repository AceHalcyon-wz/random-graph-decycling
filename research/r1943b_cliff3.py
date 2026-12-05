# -*- coding: utf-8 -*-
# r1943b_cliff3.py : d>=5 first moment with high-attempt simple-graph sampler
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1934_olap_hq.py',encoding='utf-8').read()
exec(src.split("if __name__=='__main__':")[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1943b_cliff3.json'

def sample_hi(n,d,rng,swaps=500,tries=200000):
    stubs=list(range(n))*d
    edges=None
    for _ in range(tries):
        perm=stubs[:]
        for i in range(len(perm)-1,0,-1):
            j=rng.below(i+1); perm[i],perm[j]=perm[j],perm[i]
        ok=True; es=[]; used=set()
        for i in range(0,len(perm),2):
            a,b=perm[i],perm[i+1]
            if a==b: ok=False; break
            key=(a,b) if a<b else (b,a)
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
        n1=(a,cc) if a<cc else (cc,a); n2=(b,dd) if b<dd else (dd,b)
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i]=n1; edges[j]=n2; eset.add(n1); eset.add(n2)
    return edges

def job4(n,d,G,seed,swaps=500):
    rng=Rng(seed); t0=time.time(); Xs=[]; fails=0
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    for gi in range(G):
        e=sample_hi(n,d,rng,swaps)
        if e is None: fails+=1; continue
        Xr,pfm=scan_pf(n,d,e,k)
        Xs.append(len(pfm))
    G2=len(Xs); tot=sum(Xs); EX=tot/G2 if G2 else float('nan')
    rec=dict(n=n,d=d,k=k,Greq=G,G=G2,fails=fails,events=tot,EX=EX,secs=time.time()-t0,seed=seed)
    if tot>0:
        EX2=sum(x*x for x in Xs)/G2; rec['ratio']=EX2/(EX*EX)
    print('n=%2d d=%d k=%2d Greq=%4d G=%4d fails=%4d events=%5d EX=%.5f%s  %4.0fs'%(
        n,d,k,G,G2,fails,tot,EX,('' if tot==0 else ' ratio=%.4f'%rec['ratio']),rec['secs']),flush=True)
    arr=[]
    try: arr=json.load(open(OUT,encoding='utf-8'))
    except Exception: arr=[]
    if not any(r['n']==n and r['d']==d and r['seed']==seed for r in arr):
        arr.append(rec); json.dump(arr,open(OUT,'w',encoding='utf-8'))
    return rec

pts=[(24,6,200,301024),(30,6,120,301030),(36,6,80,301036),
     (40,5,200,301040),(48,5,120,301048),(56,5,60,301056),
     (32,5,200,301032)]
for (n,d,G,seed) in pts:
    try: job4(n,d,G,seed)
    except Exception as ex: print('FAIL',n,d,repr(ex),flush=True)
print('ALL DONE')

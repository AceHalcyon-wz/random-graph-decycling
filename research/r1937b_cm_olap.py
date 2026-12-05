
# -*- coding: utf-8 -*-
# r1937b_cm_olap.py : annealed CM pf second moment WITH overlap profile p_s^CM (compare with simple-graph trough 0.61)
import json,sys,time,random
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1937_cm_pf.py',encoding='utf-8').read()
exec(src.split('def job(')[0])

def job2(n,d,G,seed,outjson=None):
    k=n*d//(2*d-2)
    rand=random.Random(seed); t0=time.time()
    Xs=[]; aggs={}; EXn=0
    for gi in range(G):
        edges=sample_cm(n,d,rand)
        X,pfs=xpf_cm(n,d,edges,k)
        Xs.append(X)
        for i in range(len(pfs)):
            a=pfs[i]
            for j in range(len(pfs)):
                s=k-(a^pfs[j]).bit_count()//2
                aggs[s]=aggs.get(s,0)+1
        if time.time()-t0>1800: break
    G2=len(Xs); EX=sum(Xs)/G2; EX2=sum(x*x for x in Xs)/G2; ratio=EX2/EX**2
    w={}
    for s in range(max(0,2*k-n),k+1):
        w[s]=comb(k,s)*comb(n-k,k-s)/comb(n,k)
    M={s:aggs.get(s,0)/G2/EX**2 for s in w}
    print('CM-OLAP n=%2d d=%d G=%4d k=%2d EX=%8.3f ratio=%.5f  sumM=%.5f chk=%.5f'%(
        n,d,G2,k,EX,ratio,sum(M.values()),ratio),flush=True)
    for s in sorted(w):
        pv=M[s]/w[s] if w[s]>0 else float('nan')
        print('   s=%2d w=%.5f M=%.5f p=%8.4f contrib=%+.5f'%(s,w[s],M[s],pv,M[s]-w[s]),flush=True)
    res=dict(n=n,d=d,k=k,G=G2,EX=EX,EX2=EX2,ratio=ratio,w={str(s):v for s,v in w.items()},
             M={str(s):v for s,v in M.items()},secs=time.time()-t0,seed=seed)
    if outjson:
        old=[]
        try: old=json.load(open(outjson))
        except Exception: old=[]
        old.append(res); json.dump(old,open(outjson,'w'))
    return res

if __name__=='__main__':
    OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1937b_cm_olap.json'
    for (n,d,G,seed) in ((21,4,100,93121),(24,4,10,93124),
                         (16,3,300,94016),(20,3,80,94020),(24,3,20,94024)):
        job2(n,d,G,seed,OUT)
    print('ALL DONE')

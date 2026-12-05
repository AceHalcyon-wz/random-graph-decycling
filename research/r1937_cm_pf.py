
# -*- coding: utf-8 -*-
# r1937_cm_pf.py : ANNEALED (configuration-model) pf second moment  -> (A4) 目标量
# 精确：X_pf = #{A: |A|=k, e(A)=k (计重数), 每分量 e=v}; 采样 CM 多重图（允许自环/双边）
import json,sys,time,random
from math import comb
sys.stdout.reconfigure(encoding='utf-8')

def sample_cm(n,d,rand):
    stubs=[]
    for v in range(n): stubs += [v]*d
    rand.shuffle(stubs)
    return [(stubs[i],stubs[i+1]) for i in range(0,len(stubs),2)]

def xpf_cm(n,d,edges,k):
    # edges: list of (u,v) with multiplicity, u<=v
    EL=[(u,v) for u,v in edges]
    E_in=lambda A: [ (u,v) for u,v in EL if (A>>u)&1 and (A>>v)&1 ]
    X=0; out=[]
    # enumerate k-subsets with Gosper's hack
    A=(1<<k)-1; lim=1<<n
    while A<lim:
        e_in=0; ok=True
        # union-find over A
        par=list(range(n)); sz=[1]*n
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        ents=[]
        for u,v in EL:
            bu=(A>>u)&1; bv=(A>>v)&1
            if bu and bv:
                e_in+=1; ents.append((u,v))
                if e_in>k: ok=False; break
        if ok and e_in==k:
            # component check: every component e=v
            for u,v in ents:
                ru,rv=find(u),find(v)
                if ru!=rv:
                    if sz[ru]<sz[rv]: ru,rv=rv,ru
                    par[rv]=ru; sz[ru]+=sz[rv]
            comps={}
            for v in range(n):
                if (A>>v)&1: comps.setdefault(find(v),[0,0])[0]+=1
            for u,v in ents: comps[find(u)][1]+=1
            if all(vv==ee for vv,ee in comps.values()):
                X+=1; out.append(A)
        # next subset
        c=A&-A; r=A+c
        A=(((r^A)>>2)//c)|r
    return X,out

def job(n,d,G,seed,outjson=None):
    k=n*d//(2*d-2)
    rand=random.Random(seed); t0=time.time()
    Xs=[]; Xr=[]
    for gi in range(G):
        edges=sample_cm(n,d,rand)
        X,out=xpf_cm(n,d,edges,k)
        Xs.append(X)
        if gi==0: print('   n=%d first-graph X=%d (%.1fs)'%(n,X,time.time()-t0),flush=True)
        if time.time()-t0>1500: break
    G2=len(Xs); EX=sum(Xs)/G2; EX2=sum(x*x for x in Xs)/G2
    ratio=EX2/(EX*EX) if EX>0 else float('nan')
    # bootstrap sem
    bs=[]
    for _ in range(300):
        idx=[rand.randrange(G2) for _ in range(G2)]
        s=sum(Xs[i] for i in idx)/G2; s2=sum(Xs[i]**2 for i in idx)/G2
        if s>0: bs.append(s2/(s*s))
    bs.sort(); sem=(bs[int(0.84*len(bs))]-bs[int(0.16*len(bs))])/2 if bs else float('nan')
    res=dict(n=n,d=d,k=k,G=G2,EX=EX,EX2=EX2,ratio=ratio,sem=sem,Xs=Xs,
             secs=time.time()-t0,seed=seed,model='CM')
    print('CM n=%2d d=%d G=%4d k=%2d EX=%9.3f ratio=%.6f+-%.6f (ratio-1)sqrt(n)=%+.4f %.0fs'%(
        n,d,G2,k,EX,ratio,sem,(ratio-1)*n**0.5,res['secs']),flush=True)
    if outjson:
        old=[]
        try: old=json.load(open(outjson))
        except Exception: old=[]
        old.append(res); json.dump(old,open(outjson,'w'))
    return res

if __name__=='__main__':
    OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1937_cm.json'
    for (n,d,G,seed) in ((21,4,150,91121),(24,4,12,91124),
                         (16,3,800,92016),(20,3,250,92020),(24,3,30,92024)):
        job(n,d,G,seed,OUT)
    print('ALL DONE')

# -*- coding: utf-8 -*-
# r2035_exact2.py : CM 下 pf 二阶矩的精确结构求和（P-核因子化；修正 Q/R 残余 stub 计数）
import sys,time,json
from math import comb,factorial
sys.stdout.reconfigure(encoding='utf-8')
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2035_exact2.json'

def dblfact_odd(m):
    r=1
    for x in range(m,0,-2): r*=x
    return r

def pf_ok(s,q,PP,PQ):
    nV=s+q; par=list(range(nV))
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    def uni(a,b):
        a=find(a); b=find(b)
        if a!=b: par[b]=a
    for (u,v) in PP: uni(u,v)
    for (u,v) in PQ: uni(u,s+v)
    ev={}; vv={}
    for (u,v),m in PP.items():
        r=find(u); ev[r]=ev.get(r,0)+m
    for (u,v),m in PQ.items():
        r=find(u); ev[r]=ev.get(r,0)+m
    for x in range(nV):
        r=find(x); vv[r]=vv.get(r,0)+1
    for r in vv:
        if ev.get(r,0)!=vv[r]: return False
    return True

def exact_pf2(n,d,verbose=True,jsonpath=None):
    k=n*d//(2*d-2)
    const=factorial(d)**n
    total=0.0; parts=[]; t00=time.time()
    for s in range(max(2*k-n,0), k+1):
        q=k-s; t=s-2*k+n
        if q<0 or t<0: continue
        ways=comb(n,s)*comb(n-s,q)*comb(n-k,q)
        pairsP=[(u,v) for u in range(s) for v in range(u,s)]
        W=[0.0]; cnt=[0]
        def rec_p(idx,PP,deg):
            if idx==len(pairsP):
                rec_q(0,PP,deg,{}, {}, [])
                return
            u,v=pairsP[idx]
            lim=(d-deg[u])//2 if u==v else min(d-deg[u],d-deg[v])
            for m in range(lim+1):
                if m: PP[(u,v)]=m; deg[u]+=m; deg[v]+=m
                rec_p(idx+1,PP,deg)
                if m: deg[u]-=m; deg[v]-=m; del PP[(u,v)]
        def rec_q(vi,PP,deg,PQ,a,qdeg):
            if vi==q:
                if not pf_ok(s,q,PP,PQ): return
                rec_r(0,PP,deg,PQ,a,qdeg,{}, {}, [])
                return
            cap=[d-deg[u]-a.get(u,0) for u in range(s)]
            cur={}
            def rec_v(u):
                if u==s:
                    tot=sum(cur.values())
                    if tot<=d:
                        for kk,vv in cur.items(): PQ[(kk,vi)]=vv
                        na=dict(a)
                        for kk,vv in cur.items(): na[kk]=na.get(kk,0)+vv
                        rec_q(vi+1,PP,deg,PQ,na,qdeg+[tot])
                        for kk in cur: del PQ[(kk,vi)]
                    return
                for m in range(0,min(max(cap[u],0),d)+1):
                    if m: cur[u]=m
                    rec_v(u+1)
                    if m: del cur[u]
            rec_v(0)
        def rec_r(wi,PP,deg,PQ,a,qdeg,PR,b,rdeg):
            if wi==q:
                rem=[d-deg[u]-a.get(u,0)-b.get(u,0) for u in range(s)]
                if any(x<0 for x in rem): return
                if sum(rem)!=d*t: return
                Mq=sum(d-x for x in qdeg); Mr=sum(d-x for x in rdeg)
                if Mq!=Mr: return
                if not pf_ok(s,q,PP,PR): return
                w=const
                for (u,v),m in PP.items():
                    if u==v: w/=(2**m)*factorial(m)
                    else: w/=factorial(m)
                for m in PQ.values(): w/=factorial(m)
                for m in PR.values(): w/=factorial(m)
                w*=factorial(d*t)/factorial(d)**t
                for x in rem: w/=factorial(x)
                w*=factorial(Mq)
                for x in qdeg: w/=factorial(d-x)
                for x in rdeg: w/=factorial(d-x)
                W[0]+=w; cnt[0]+=1
                return
            cap=[d-deg[u]-a.get(u,0)-b.get(u,0) for u in range(s)]
            cur={}
            def rec_v(u):
                if u==s:
                    tot=sum(cur.values())
                    if tot<=d:
                        for kk,vv in cur.items(): PR[(kk,wi)]=vv
                        nb=dict(b)
                        for kk,vv in cur.items(): nb[kk]=nb.get(kk,0)+vv
                        rec_r(wi+1,PP,deg,PQ,a,qdeg,PR,nb,rdeg+[tot])
                        for kk in cur: del PR[(kk,wi)]
                    return
                for m in range(0,min(max(cap[u],0),d)+1):
                    if m: cur[u]=m
                    rec_v(u+1)
                    if m: del cur[u]
            rec_v(0)
        rec_p(0,{},[0]*s)
        contrib=ways*W[0]/dblfact_odd(d*n-1)
        total+=contrib
        parts.append(dict(s=s,q=q,t=t,ways=ways,W=W[0],structs=cnt[0],contrib=contrib,secs=round(time.time()-t00,1)))
        if verbose: print('  s=%d q=%d t=%d ways=%d structs=%d W=%.6e contrib=%.8f  %.1fs'%(s,q,t,ways,cnt[0],W[0],contrib,time.time()-t00),flush=True)
    if jsonpath: json.dump(dict(n=n,d=d,EX2=total,parts=parts,secs=time.time()-t00),open(jsonpath,'w',encoding='utf-8'))
    return total,parts

if __name__=='__main__':
    for (n,d) in [(4,3),(6,4),(8,3)]:
        print('=== n=%d d=%d'%(n,d),flush=True)
        t0=time.time(); tot,parts=exact_pf2(n,d); print('EXACT E[pf^2] = %.8f  secs=%.1f'%(tot,time.time()-t0),flush=True)
        json.dump(dict(n=n,d=d,EX2=tot,parts=parts,secs=time.time()-t0),open(OUT.replace('.json','_%d_%d.json'%(n,d)),'w',encoding='utf-8'))

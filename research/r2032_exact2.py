# -*- coding: utf-8 -*-
# r2032_exact2.py : CM 下 pf 二阶矩的精确结构求和（四区域 P-核心因子化）
import sys,time,json
from math import comb,factorial
sys.stdout.reconfigure(encoding='utf-8')
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2032_exact2.json'

def dblfact_odd(m):  # (m)!! for odd m
    r=1
    for x in range(m,0,-2): r*=x
    return r

def comps_unicyclic(s, q, PP, PQ, d):
    # PP: dict (u,v)->mult  u<=v in P range(s); PQ: dict (u,v)->mult (u in P, v in Q as index 0..q-1)
    nV=s+q
    par=list(range(nV))
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    def uni(a,b):
        a=find(a); b=find(b)
        if a!=b: par[b]=a
    e={}
    for (u,v),m in PP.items():
        uni(u,v); e[v if False else (u if u==v else u)]=0
    # 统计每分量边数与顶点数
    ev={}; vv={}
    def addcomp(x,de):
        r=find(x); ev[r]=ev.get(r,0)+de
    for (u,v),m in PP.items():
        if u==v:
            addcomp(u,m)
        else:
            uni(u,v); addcomp(u,m)
    for (u,v),m in PQ.items():
        uni(u,s+v); addcomp(u,m)
    # 分量顶点数
    for x in range(nV): vv[find(x)]=vv.get(find(x),0)+1
    for r in ev:
        if ev[r]!=vv.get(r,0): return False
    return True

def exact_pf2(n,d,verbose=True):
    k=n*d//(2*d-2); assert 2*d-2>0
    const=factorial(d)**n
    total=0.0; parts=[]
    t0=time.time()
    for s in range(max(2*k-n,0), k+1):
        q=k-s; t=s-2*k+n
        if q<0 or t<0: continue
        ways=comb(n,s)*comb(n-s,q)*comb(n-k,q)
        # 枚举 P-核心 PP 多重图（u<=v，度<=d）
        pairsP=[(u,v) for u in range(s) for v in range(u,s)]
        W=0.0; cnt=0
        PP={}; deg=[0]*s
        def rec_p(idx):
            nonlocal W,cnt
            if idx==len(pairsP):
                if sum(deg)!=2*sum(PP.values()): return
                rec_q(0,{},{})
                return
            u,v=pairsP[idx]
            lim=d
            if u==v:
                lim=(d-deg[u])//2
            else:
                lim=min(d-deg[u],d-deg[v])
            for m in range(lim+1):
                if m:
                    PP[(u,v)]=m; deg[u]+=m; deg[v]+=m
                rec_p(idx+1)
                if m:
                    deg[u]-=m; deg[v]-=m; del PP[(u,v)]
        def rec_q(vi,PQ,a):
            # 枚举 Q 顶点 vi 的 P-附着向量
            if vi==q:
                # 检查 pf(A)
                if not comps_unicyclic(s,q,PP,PQ,d): return
                rec_r(0,{},{})
                return
            cap=[d-deg[u]-(a.get(u,0)) for u in range(s)]
            # 向量 m_u, sum<=d, m_u<=cap[u]
            cur={}
            def rec_v(u):
                if u==s:
                    tot=sum(cur.values())
                    if tot<=d:
                        for kk,vv in cur.items(): PQ[(kk,vi)]=vv
                        rec_q(vi+1,PQ,{kk:a.get(kk,0)+cur.get(kk,0) for kk in set(list(a.keys())+list(cur.keys()))})
                        for kk in list(cur.keys()): del PQ[(kk,vi)]
                    return
                for m in range(0,min(cap[u],d)+1):
                    if m: cur[u]=m
                    rec_v(u+1)
                    if m: del cur[u]
            rec_v(0)
        def rec_r(wi,PR,b):
            if wi==q:
                # S 注入
                rem=[d-deg[u]-(a.get(u,0))-(b.get(u,0)) for u in range(s)]
                if any(x<0 for x in rem): return
                if sum(rem)!=d*t: return
                Mq=sum(d-a.get(u,0) for u in range(s))  # Q 残余
                Mr=sum(d-b.get(u,0) for u in range(s))
                if Mq!=Mr or Mq<0: return
                # pf(A')
                if not comps_unicyclic(s,q,PP,PR,d): return
                # 权重
                w=const
                for (u,v),m in PP.items():
                    w/=factorial(m)
                    if u==v: w/= (2**m)*factorial(m)
                for key,m in PQ.items(): w/=factorial(m)
                for key,m in PR.items(): w/=factorial(m)
                w*=factorial(d*t)
                for x in rem: w/=factorial(x)
                w*=factorial(Mq)
                for u in range(s): w/=factorial(d-a.get(u,0))
                for w2 in range(s): w/=factorial(d-b.get(w2,0))
                W+=w; cnt+=1
                return
            cap=[d-deg[u]-(a.get(u,0))-(b.get(u,0)) for u in range(s)]
            cur={}
            def rec_v(u):
                if u==s:
                    if sum(cur.values())<=d:
                        for kk,vv in cur.items(): PR[(kk,wi)]=vv
                        rec_r(wi+1,PR,{kk:b.get(kk,0)+cur.get(kk,0) for kk in set(list(b.keys())+list(cur.keys()))})
                        for kk in list(cur.keys()): del PR[(kk,wi)]
                    return
                for m in range(0,min(cap[u] if cap[u]>0 else 0,d)+1):
                    if m: cur[u]=m
                    rec_v(u+1)
                    if m: del cur[u]
            rec_v(0)
        def rec_r_top():
            pass
        rec_p(0)
        contrib=ways*W/dblfact_odd(d*n-1)
        total+=contrib
        parts.append(dict(s=s,q=q,t=t,ways=ways,W=W,structs=cnt,contrib=contrib,secs=time.time()-t0))
        if verbose: print('  s=%d q=%d t=%d ways=%d structs=%d W=%.6e contrib=%.8f  %.1fs'%(s,q,t,ways,cnt,W,contrib,time.time()-t0),flush=True)
    return total,parts

def brute_pf2(n,d):
    # 穷举全部 stub 配对的精确 E[X^2]（仅小 n 可用）
    import itertools
    stubs=list(range(n))*d
    m=len(stubs); k=n*d//(2*d-2)
    tot=0; tot1=0; tot2=0; cnt=0
    # 生成完美匹配
    def rec(remaining,edges):
        nonlocal tot,tot1,tot2,cnt
        if not remaining:
            # 枚举 k-子集
            X=0
            for A in itertools.combinations(range(n),k):
                sa=set(A)
                par={v:v for v in A}
                def find(a):
                    while par[a]!=a: par[a]=par[par[a]]; a=par[a]
                    return a
                ee={}; vv={v:1 for v in A}
                ok=True; ne=0
                for (u,v) in edges:
                    if u in sa and v in sa:
                        ne+=1
                        a=find(u); b=find(v)
                        if a!=b: par[b]=a
                for v in A: vv[find(v)]=vv.get(find(v),0)+0
                comps={}
                for v in A: comps.setdefault(find(v),[0,0])
                for v in A: comps[find(v)][0]+=1
                for (u,v) in edges:
                    if u in sa and v in sa: comps[find(u)][1]+=1
                for r,(cntv,cnte) in comps.items():
                    if cnte!=cntv: ok=False; break
                if ok: X+=1
            tot1+=X; tot2+=X*X; cnt+=1
            return
        u=remaining[0]
        for i in range(1,len(remaining)):
            v=remaining[i]
            rec(remaining[1:i]+remaining[i+1:],edges+[(u,v)])
    rec(stubs,[])
    return tot1/cnt,tot2/cnt,cnt

if __name__=='__main__':
    res=[]
    for (n,d) in [(4,3),(6,4),(8,3)]:
        print('=== n=%d d=%d'%(n,d),flush=True)
        t0=time.time()
        tot,parts=exact_pf2(n,d)
        dt=time.time()-t0
        print('EXACT E X_pf^2 = %.8f  ratio needs E X ; secs=%.1f'%(tot,dt),flush=True)
        res.append(dict(n=n,d=d,EX2=tot,parts=parts,secs=dt))
    json.dump(res,open(OUT,'w',encoding='utf-8'))
    print('saved')

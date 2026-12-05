import sys, json, time, random, math
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1655_enum import rand_reg_simple, pf_check
from math import comb
def list_indep(adj, n, m):
    res=[]
    full=(1<<n)-1
    def dfs(v, chosen, cand):
        if len(chosen)==m:
            res.append(sum(1<<x for x in chosen)); return
        rem=n-v-chosen.count(-1)*0
        while v<n:
            if (cand>>v)&1:
                if n-v < m-len(chosen): return
                dfs(v+1, chosen+[v], cand & ~adj[v] & ~((1<<(v+1))-1))
            v+=1
    dfs(0, [], full)
    return res
def run(n,d,G,seed=11,batch=64,profile=True):
    rng=random.Random(seed); k=(d*n)//(2*d-2); m=n-k
    s1r=s2r=0.0; s1p=s2p=0.0; mx=0
    accr=[0.0,0.0]; accp=[0.0,0.0]; bn=0; br=[]; bp=[]
    prof={}; profp={}
    t0=time.time()
    for g in range(G):
        adj=rand_reg_simple(n,d,rng)
        lst=list_indep(adj,n,m)
        xr=len(lst)
        lstp=[b for b in lst if pf_check(adj,n,b)]
        xp=len(lstp)
        s1r+=xr; s2r+=xr*xr; s1p+=xp; s2p+=xp*xp; mx=max(mx,xr)
        accr[0]+=xr; accr[1]+=xr*xr; accp[0]+=xp; accp[1]+=xp*xp; bn+=1
        if profile:
            for i in range(xr):
                bi=lst[i]
                for j in range(xr):
                    t=bin(bi & lst[j]).count('1')
                    prof[t]=prof.get(t,0)+1
            for i in range(xp):
                bi=lstp[i]
                for j in range(xp):
                    t=bin(bi & lstp[j]).count('1')
                    profp[t]=profp.get(t,0)+1
        if bn==batch:
            br.append((accr[0]/bn,accr[1]/bn)); bp.append((accp[0]/bn,accp[1]/bn))
            accr=[0.0,0.0]; accp=[0.0,0.0]; bn=0
    el=time.time()-t0
    if bn>0: br.append((accr[0]/bn,accr[1]/bn)); bp.append((accp[0]/bn,accp[1]/bn))
    def st(vals,idx):
        xs=[v[idx] for v in vals]; nn=len(xs); mu=sum(xs)/nn
        sd=math.sqrt(sum((x-mu)**2 for x in xs)/(nn-1)) if nn>2 else float('nan')
        return mu, sd/math.sqrt(nn)
    m1r,e1r=st(br,0); m2r,e2r=st(br,1); m1p,e1p=st(bp,0); m2p,e2p=st(bp,1)
    out=dict(n=n,d=d,G=G,sec=el,batches=len(br),Eraw=m1r,sEraw=e1r,Eraw2=m2r,sEraw2=e2r,
             ratio_raw=m2r/(m1r*m1r),Epf=m1p,sEpf=e1p,Epf2=m2p,sEpf2=e2p,
             ratio_pf=(m2p/(m1p*m1p)) if m1p>0 else None,maxX=mx)
    if profile:
        # rho(t) = E[N_t]/(G * C(n,m) * C(m,t) * C(n-m,m-t))
        out['rho_raw']={str(t):(prof[t]/G)/(comb(n,m)*comb(m,t)*comb(n-m,m-t)) for t in sorted(prof)}
        if profp: out['rho_pf']={str(t):(profp[t]/G)/(comb(n,m)*comb(m,t)*comb(n-m,m-t)) for t in sorted(profp)}
    return out
if __name__=='__main__':
    jobs=[(12,4,20000),(15,4,12000),(18,4,7000),(21,4,4000),(12,3,12000),(16,3,6000),(20,3,3000),(24,4,1200,False),(24,3,1500,False)]
    for jb in jobs:
        if len(jb)==4: n,d,G,pr=jb
        else: n,d,G=jb; pr=True
        r=run(n,d,G,profile=pr)
        print(json.dumps(r,ensure_ascii=False),flush=True)
import sys, json, time, random, math
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1655_enum import rand_reg_simple, count_x
def mc(n,d,G,seed=1,batch=64):
    rng=random.Random(seed)
    k=(d*n)//(2*d-2); m=n-k
    s1r=s2r=s1p=s2p=0.0; mx=0
    br=[]; bp=[]; accr=[0.0,0.0]; accp=[0.0,0.0]; bn=0
    t0=time.time()
    for g in range(G):
        adj=rand_reg_simple(n,d,rng)
        xr,xp=count_x(adj,n,m)
        s1r+=xr; s2r+=xr*xr; s1p+=xp; s2p+=xp*xp; mx=max(mx,xr)
        accr[0]+=xr; accr[1]+=xr*xr; accp[0]+=xp; accp[1]+=xp*xp; bn+=1
        if bn==batch:
            br.append((accr[0]/bn,accr[1]/bn)); bp.append((accp[0]/bn,accp[1]/bn))
            accr=[0.0,0.0]; accp=[0.0,0.0]; bn=0
    el=time.time()-t0
    if bn>0:
        br.append((accr[0]/bn,accr[1]/bn)); bp.append((accp[0]/bn,accp[1]/bn))
    def stat(vals,idx):
        xs=[v[idx] for v in vals]; nn=len(xs); mu=sum(xs)/nn
        if nn<3: return mu,float('nan')
        var=sum((x-mu)**2 for x in xs)/(nn-1); return mu, math.sqrt(var/nn)
    m1r,e1r=stat(br,0); m2r,e2r=stat(br,1)
    m1p,e1p=stat(bp,0); m2p,e2p=stat(bp,1)
    out=dict(n=n,d=d,G=G,batch=batch,batches=len(br),sec=el,
             Eraw=m1r,sEraw=e1r,Eraw2=m2r,sEraw2=e2r,ratio_raw=m2r/(m1r*m1r),
             Epf=m1p,sEpf=e1p,Epf2=m2p,sEpf2=e2p,ratio_pf=m2p/(m1p*m1p) if m1p>0 else None,
             maxX=mx)
    if e2r==e2r and m2r>0: out['sratio_raw']=out['ratio_raw']*math.sqrt((e2r/m2r)**2+4*(e1r/m1r)**2)
    if m1p>0 and e2p==e2p and m2p>0: out['sratio_pf']=out['ratio_pf']*math.sqrt((e2p/m2p)**2+4*(e1p/m1p)**2)
    return out
if __name__=='__main__':
    jobs=[(12,4,3000),(21,4,300)]
    for n,d,G in jobs:
        r=mc(n,d,G,seed=7)
        print(json.dumps(r,ensure_ascii=False),flush=True)
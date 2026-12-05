import sys, json, time, random, math
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1655_enum import rand_reg_simple, count_x
def run(n,d,G,seed=11,batch=64):
    rng=random.Random(seed); k=(d*n)//(2*d-2); m=n-k
    accr=[0.0,0.0]; accp=[0.0,0.0]; bn=0; br=[]; bp=[]; mx=0
    t0=time.time()
    for g in range(G):
        adj=rand_reg_simple(n,d,rng)
        xr,xp=count_x(adj,n,m)
        accr[0]+=xr; accr[1]+=xr*xr; accp[0]+=xp; accp[1]+=xp*xp; bn+=1; mx=max(mx,xr)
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
             Epf=m1p,sEpf=e1p,Epf2=m2p,sEpf2=e2p,maxX=mx)
    out['ratio_raw']=m2r/(m1r*m1r); out['kappa_raw']=out['ratio_raw']-1-1/m1r
    if m1p>0:
        out['ratio_pf']=m2p/(m1p*m1p); out['kappa_pf']=out['ratio_pf']-1-1/m1p
    else: out['ratio_pf']=None
    return out
if __name__=='__main__':
    jobs=[(12,4,30000),(15,4,20000),(18,4,12000),(21,4,8000),(24,4,2500),(12,3,20000),(16,3,12000),(20,3,6000),(24,3,3000)]
    for n,d,G in jobs:
        r=run(n,d,G)
        print(json.dumps(r,ensure_ascii=False),flush=True)
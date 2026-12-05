# -*- coding: utf-8 -*-
import sys, math, random, json, time
sys.stdout.reconfigure(encoding='utf-8')
def stats2(n,d,k,rng):
    Astub=list(range(k))*d
    Bstub=list(range(k,n))*d
    dm=len(Bstub); rng.shuffle(Bstub); rng.shuffle(Astub)
    ch=Astub[:dm]; left=Astub[dm:]
    ab={}
    for i in range(dm):
        key=Bstub[i]*k+ch[i]; ab[key]=ab.get(key,0)+1
    badAB=sum(c-1 for c in ab.values() if c>1)
    rng.shuffle(left)
    par=list(range(k))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    L=0; aa={}
    Ln=len(left)
    for i in range(0,Ln,2):
        u=left[i]; v=left[i+1]
        if u==v:
            L+=1
        else:
            key=(u*k+v) if u<v else (v*k+u)
            aa[key]=aa.get(key,0)+1
        a=find(u); b=find(v)
        if a!=b: par[a]=b
    D1=sum(1 for c in aa.values() if c>1)
    D2=sum(c*(c-1)//2 for c in aa.values())
    vc={}; ec={}
    for w in range(k):
        r=find(w); vc[r]=vc.get(r,0)+1
    for i in range(0,Ln,2):
        r=find(left[i]); ec[r]=ec.get(r,0)+1
    pf=all(ec.get(r,0)==c for r,c in vc.items())
    return pf,L,D1,D2,badAB
def run(n,d,npf_t,nsamp_max,seed):
    k=(d*n)//(2*d-2); rng=random.Random(seed)
    npf=0; ns=0
    sL=0.0; sD1=0.0; sD2=0.0; sLL=0.0; sD1D1=0.0; sD2D2=0.0; sLD1=0.0; sLD2=0.0
    hist={}
    while npf<npf_t and ns<nsamp_max:
        pf,L,D1,D2,bAB=stats2(n,d,k,rng); ns+=1
        if pf:
            npf+=1; sL+=L; sD1+=D1; sD2+=D2
            sLL+=L*L; sD1D1+=D1*D1; sD2D2+=D2*D2; sLD1+=L*D1; sLD2+=L*D2
            key=L+D2; hist[key]=hist.get(key,0)+1
    out=dict(n=n,d=d,k=k,npf=npf,nsamp=ns,rate=ns/npf if npf else None,
             EL=sL/npf,ED1=sD1/npf,ED2=sD2/npf,
             ELL=sLL/npf,ED1D1=sD1D1/npf,ED2D2=sD2D2/npf,ELD1=sLD1/npf,ELD2=sLD2/npf,
             hist=hist)
    out['VarL']=out['ELL']-out['EL']**2
    out['VarD1']=out['ED1D1']-out['ED1']**2
    out['VarD2']=out['ED2D2']-out['ED2']**2
    out['Cov1']=out['ELD1']-out['EL']*out['ED1']
    out['Cov2']=out['ELD2']-out['EL']*out['ED2']
    out['VarSum2']=out['VarL']+out['VarD2']+2*out['Cov2']
    out['VarSum1']=out['VarL']+out['VarD1']+2*out['Cov1']
    return out
if __name__=='__main__':
    t0=time.time(); res=[]
    for (n,d,nt,nmax) in ((12,4,250000,1500000),(15,4,250000,1500000),(18,4,250000,2000000),(24,4,250000,3000000),(30,4,150000,3000000)):
        o=run(n,d,nt,nmax,7*n+d); res.append(o)
        print(json.dumps({k:v for k,v in o.items() if k!='hist'}),flush=True)
        print('  hist',sorted(o['hist'].items())[:8],flush=True)
    json.dump(res,open('logs/r1845_joint.json','w'),indent=1)
    print('t=%.1fs'%(time.time()-t0))

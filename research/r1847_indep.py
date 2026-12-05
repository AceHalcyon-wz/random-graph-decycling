# -*- coding: utf-8 -*-
import sys, math, random, json, time
sys.stdout.reconfigure(encoding='utf-8')
def stats3(n,d,k,rng):
    Astub=list(range(k))*d; Bstub=list(range(k,n))*d
    dm=len(Bstub); rng.shuffle(Bstub); rng.shuffle(Astub)
    ch=Astub[:dm]; left=Astub[dm:]
    ab={}
    for i in range(dm):
        key=Bstub[i]*k+ch[i]; ab[key]=ab.get(key,0)+1
    AB=sum(c-1 for c in ab.values() if c>1)
    AB2=sum(c*(c-1)//2 for c in ab.values())
    rng.shuffle(left)
    par=list(range(k)); vc=[0]*k
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    L=0; aa={}
    Ln=len(left)
    for i in range(0,Ln,2):
        u=left[i]; v=left[i+1]
        if u==v: L+=1
        else:
            key=(u*k+v) if u<v else (v*k+u)
            aa[key]=aa.get(key,0)+1
        a=find(u); b=find(v)
        if a!=b: par[a]=b
    D=sum(c*(c-1)//2 for c in aa.values())
    for w in range(k): vc[find(w)]+=1
    ec={}
    for i in range(0,Ln,2):
        r=find(left[i]); ec[r]=ec.get(r,0)+1
    pf=all(ec.get(r,0)==vc[r] for r in range(k) if vc[r]>0)
    return pf,L,D,AB,AB2
def run(n,d,npf_t,nmax,seed):
    k=(d*n)//(2*d-2); rng=random.Random(seed)
    npf=0; ns=0
    sT=0.0; sA=0.0; sTT=0.0; sAA=0.0; sTA=0.0
    sA2=0.0; sT2=0.0
    cond={}
    while npf<npf_t and ns<nmax:
        pf,L,D,AB,A2=stats3(n,d,k,rng); ns+=1
        if pf:
            npf+=1; T=L+D
            sT+=T; sA+=AB; sTT+=T*T; sAA+=AB*AB; sTA+=T*AB
            sT2+=T; sA2+=AB
            c=cond.setdefault(T,[0,0]); c[0]+=1; c[1]+=AB
    mT=sT/npf; mA=sA/npf
    VarT=sTT/npf-mT*mT; VarA=sAA/npf-mA*mA; Cov=sTA/npf-mT*mA
    condm={j:(v[1]/v[0],v[0]) for j,v in sorted(cond.items()) if v[0]>300}
    out=dict(n=n,d=d,k=k,npf=npf,ET=mT,EAB=mA,VarT=VarT,VarAB=VarA,Cov=Cov,
             VarTot=VarT+VarA+2*Cov,cond=condm)
    return out
if __name__=='__main__':
    t0=time.time(); res=[]
    for (n,d,nt,nmax) in ((12,4,250000,1500000),(15,4,250000,1500000),(18,4,250000,2000000),(24,4,250000,3000000),(30,4,150000,3000000),(36,4,120000,3000000)):
        o=run(n,d,nt,nmax,11*n+d); res.append(o)
        print(json.dumps({k:v for k,v in o.items() if k!='cond'}),flush=True)
        print('  cond E[AB|T=j]:',[(j,round(v[0],3),v[1]) for j,v in o['cond'].items()][:8],flush=True)
    json.dump(res,open('logs/r1847_indep.json','w'),indent=1)
    print('t=%.1fs'%(time.time()-t0))

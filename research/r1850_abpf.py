# -*- coding: utf-8 -*-
# R1664: single-convention (AB1 = sum 1[n_ba>=2]) pf-conditional statistics:
# E[T], E[AB], Var(T), Var(AB), Cov(T,AB), Var(T+AB), u-hist, j-hist; d=4 n=12..36, d=3 n=16..36.
import sys, math, random, json
sys.stdout.reconfigure(encoding='utf-8')

def one(n,d,k,rng):
    Astub=list(range(k))*d; Bstub=list(range(k,n))*d
    dk=len(Astub); dm=len(Bstub)
    rng.shuffle(Bstub); rng.shuffle(Astub)
    ch=Astub[:dm]; left=Astub[dm:]
    ab={}
    for i in range(dm):
        key=Bstub[i]*k+ch[i]; ab[key]=ab.get(key,0)+1
    AB=0
    for c in ab.values():
        if c>=2: AB+=1
    jcnt=[0]*k
    for a in ch: jcnt[a]+=1
    rng.shuffle(left)
    par=list(range(k))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    L=len(left); loops=0; dbl=0; seen={}
    for i in range(0,L,2):
        u=left[i]; v=left[i+1]
        if u==v: loops+=1
        else:
            key=(u*k+v) if u<v else (v*k+u)
            c=seen.get(key,0)+1; seen[key]=c
            if c==2: dbl+=1
        a=find(u); b=find(v)
        if a!=b: par[a]=b
    vc={}; ec={}
    for w in range(k):
        r=find(w); vc[r]=vc.get(r,0)+1
    for i in range(0,L,2):
        r=find(left[i]); ec[r]=ec.get(r,0)+1
    pf=all(ec.get(r,0)==c for r,c in vc.items())
    return pf,loops+dbl,AB,jcnt,loops,dbl

res=[]
for (n,d,nsamp) in ((12,4,300000),(15,4,300000),(18,4,250000),(24,4,200000),(30,4,150000),(36,4,120000),
                    (16,3,300000),(20,3,250000),(28,3,400000),(36,3,400000)):
    k=(d*n)//(2*d-2)
    if (2*d-2)*k!=d*n: continue
    rng=random.Random(777000+n*13+d)
    npf=0; sT=0.0; sA=0.0; sTT=0.0; sAA=0.0; sTA=0.0
    uh=[0]*(d+1); totu=0
    for _ in range(nsamp):
        pf,T,AB,jc,lo,db=one(n,d,k,rng)
        if pf:
            npf+=1; sT+=T; sA+=AB; sTT+=T*T; sAA+=AB*AB; sTA+=T*AB
            for c in jc: uh[c]+=1
            totu+=k
    if npf<200: res.append(dict(n=n,d=d,k=k,npf=npf,note='too few')); continue
    ET=sT/npf; EA=sA/npf
    VarT=sTT/npf-ET*ET; VarA=sAA/npf-EA*EA; Cov=sTA/npf-ET*EA
    sdT=math.sqrt(max(VarT,1e-12)/npf); sdA=math.sqrt(max(VarA,1e-12)/npf)
    row=dict(n=n,d=d,k=k,npf=npf,Ppf=npf/nsamp,ET=ET,EA=EA,VarT=VarT,VarA=VarA,Cov=Cov,
        VarTot=VarT+VarA+2*Cov,corr=Cov/math.sqrt(VarT*VarA),
        sem_ET=sdT,sem_EA=sdA,sem_VarA=math.sqrt(max(2*VarA*VarA/npf,0)),
        sem_Cov=math.sqrt(max((VarT*VarA+Cov*Cov)/npf,0)),
        jhist=[uh[c]/totu for c in range(d+1)])
    res.append(row)
    print('n=%2d d=%d k=%2d npf=%6d ET=%.4f+-%.4f ET2=%.4f EA=%.4f+-%.4f VarT=%.4f+-%.4f VarA=%.4f Cov=%+.4f+-%.4f corr=%+.3f VarTot=%.4f jhist=%s'%(
        n,d,k,npf,ET,sdT,ET*ET,EA,sdA,VarT,math.sqrt(2*VarT*VarT/npf),VarA,Cov,math.sqrt((VarT*VarA+Cov*Cov)/npf),row['corr'],row['VarTot'],
        '['+','.join('%.4f'%x for x in row['jhist'])+']'))
    sys.stdout.flush()
json.dump(res,open('logs/r1850_abpf.json','w'),indent=1)
print('done')

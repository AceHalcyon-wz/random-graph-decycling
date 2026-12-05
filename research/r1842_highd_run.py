# -*- coding: utf-8 -*-
# r1842_highd_run.py : conditional-measure measurement at d=5,6,7 : lamA_pf, lamAB_pf, idle-stub histogram
import sys, math, random, json, time
sys.stdout.reconfigure(encoding='utf-8')
def measure(n,d,nsamp,seed):
    k=(d*n)//(2*d-2); m=n-k; dk=d*k; dm=d*m
    rng=random.Random(seed)
    Astub=list(range(k))*d; Bstub=list(range(k,n))*d
    npf=0; sA=0.0; sAB=0.0; sS2=0.0; sS2sq=0.0; hist={}; nsp=0
    for _ in range(nsamp):
        a=Astub[:]; b=Bstub[:]
        rng.shuffle(b); rng.shuffle(a)
        ch=a[:dm]; left=a[dm:]
        ab={}; badAB=0
        for i in range(dm):
            key=(b[i]-k)*k+ch[i]
            c=ab.get(key,0)+1; ab[key]=c
            if c==2: badAB+=1
        rng.shuffle(left); L=len(left)
        par=list(range(k))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        loops=0; aa={}; badAA=0
        for i in range(0,L,2):
            u=left[i]; v=left[i+1]
            if u==v: loops+=1
            else:
                key=(u*k+v) if u<v else (v*k+u)
                c=aa.get(key,0)+1; aa[key]=c
                if c==2: badAA+=1
            x=find(u); y=find(v)
            if x!=y: par[x]=y
        vc={}; ec={}
        for w in range(k):
            r=find(w); vc[r]=vc.get(r,0)+1
        for i in range(0,L,2):
            r=find(left[i]); ec[r]=ec.get(r,0)+1
        if not all(ec.get(r,0)==c for r,c in vc.items()): continue
        npf+=1; sA+=loops+badAA; sAB+=badAB
        if loops+badAA+badAB==0: nsp+=1
        cnt=[0]*k
        for w in left: cnt[w]+=1
        S2=0
        for w in range(k):
            uu=d-cnt[w]; S2+=uu*(uu-1)//2; hist[uu]=hist.get(uu,0)+1
        sS2+=S2; sS2sq+=S2*S2
    lamA=sA/npf; lamAB=sAB/npf; S2m=sS2/npf
    vS2=max(sS2sq/npf-S2m*S2m,0.0)
    return dict(n=n,d=d,k=k,m=m,npf=npf,nsamp=nsamp,lamA=lamA,semA=math.sqrt(lamA/npf),lamAB=lamAB,
                semAB=math.sqrt(lamAB/npf),S2=S2m,S2_sem=math.sqrt(vS2/npf),
                predAB=(d-1)/(d*m-1)*S2m,predAB_sem=(d-1)/(d*m-1)*math.sqrt(vS2/npf),
                hist={str(a):b/npf/k for a,b in sorted(hist.items())},Psp=nsp/npf)
out=[]
for (n,d) in ((16,5),(24,5),(20,6),(24,7)):
    t=time.time(); r=measure(n,d,150000,999+n)
    r['t']=round(time.time()-t,1); out.append(r)
    print('d=%d n=%2d k=%2d npf=%6d  lamA=%.4f+-%.4f  lamAB=%.4f+-%.4f  (d-1)/(dm-1)*S2=%.4f+-%.4f  Psp=%.4f  hist=%s  t=%.1fs'%(
        d,n,r['k'],r['npf'],r['lamA'],r['semA'],r['lamAB'],r['semAB'],r['predAB'],r['predAB_sem'],r['Psp'],
        {kk:round(vv,4) for kk,vv in r['hist'].items()},r['t']))
    json.dump(out,open('logs/r1842_highd.json','w'),indent=1)

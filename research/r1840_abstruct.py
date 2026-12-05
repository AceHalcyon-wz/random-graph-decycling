# -*- coding: utf-8 -*-
# r1840_abstruct.py : structural identity for lambda^AB_pf :  E_pf[badAB] = (d-1)/(dm-1) * E_pf[ sum_a C(u_a,2) ]
import sys, math, random, json
sys.stdout.reconfigure(encoding='utf-8')
def sample(n,d,nsamp,seed):
    k=(d*n)//(2*d-2); m=n-k; dk=d*k; dm=d*m
    rng=random.Random(seed)
    npf=0; sAB=0.0; sS2=0.0; sS2sq=0.0; hist={}
    Astub=list(range(k))*d; Bstub=list(range(k,n))*d
    for _ in range(nsamp):
        a=Astub[:]; b=Bstub[:]
        rng.shuffle(b); rng.shuffle(a)
        ch=a[:dm]; left=a[dm:]
        # AB bad count (repeat-beyond-first convention)
        ab={}; badAB=0
        for i in range(dm):
            key=(b[i]-k)*k+ch[i]
            c=ab.get(key,0)+1; ab[key]=c
            if c==2: badAB+=1
        # A-side pairing
        rng.shuffle(left); L=len(left)
        par=list(range(k))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        for i in range(0,L,2):
            u=left[i]; v=left[i+1]
            x=find(u); y=find(v)
            if x!=y: par[x]=y
        vc={}; ec={}
        for w in range(k):
            r=find(w); vc[r]=vc.get(r,0)+1
        for i in range(0,L,2):
            r=find(left[i]); ec[r]=ec.get(r,0)+1
        if not all(ec.get(r,0)==c for r,c in vc.items()): continue
        npf+=1; sAB+=badAB
        # idle stubs per A vertex: u_a = d - (#occurrences in left)
        cnt=[0]*k
        for w in left: cnt[w]+=1
        S2=0
        for w in range(k):
            uu=d-cnt[w]
            S2+=uu*(uu-1)//2
            hist[uu]=hist.get(uu,0)+1
        sS2+=S2; sS2sq+=S2*S2
    lamAB=sAB/npf; S2m=sS2/npf
    varS2=sS2sq/npf-S2m*S2m
    return dict(n=n,d=d,k=k,m=m,dm=d*m,npf=npf,lamAB=lamAB,S2=S2m,S2_sem=math.sqrt(max(varS2,0)/npf),
                pred=(d-1)/(d*m-1)*S2m, pred_sem=(d-1)/(d*m-1)*math.sqrt(max(varS2,0)/npf),
                hist={str(a):b/npf/k for a,b in sorted(hist.items())}, lamAB_sem=math.sqrt(lamAB/npf*1.0))
out=[]
for (n,d) in ((48,4),(36,3)):
    r=sample(n,d,400000,777+n)
    out.append(r)
    print('d=%d n=%2d  npf=%d  lamAB=%.4f+-%.4f  E[S2]=%.3f+-%.3f  (d-1)/(dm-1)*E[S2]=%.4f+-%.4f  hist(u)=%s'%(
        d,n,r['npf'],r['lamAB'],r['lamAB_sem'],r['S2'],r['S2_sem'],r['pred'],r['pred_sem'],
        {kk:round(vv,4) for kk,vv in r['hist'].items()}))
json.dump(out,open('logs/r1840_abstruct.json','w'),indent=1)
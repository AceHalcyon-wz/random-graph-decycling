# -*- coding: utf-8 -*-
# r1843_abconv.py : three AB conventions in the conditional measure + identity test
import sys, math, random, json
sys.stdout.reconfigure(encoding='utf-8')
def measure(n,d,nsamp,seed):
    k=(d*n)//(2*d-2); m=n-k; dm=d*m
    rng=random.Random(seed)
    Astub=list(range(k))*d; Bstub=list(range(k,n))*d
    npf=0; c1=0.0; c2=0.0; c3=0.0; sS2=0.0; sS2sq=0.0
    for _ in range(nsamp):
        a=Astub[:]; b=Bstub[:]
        rng.shuffle(b); rng.shuffle(a)
        ch=a[:dm]; left=a[dm:]
        ab={}
        for i in range(dm):
            key=(b[i]-k)*k+ch[i]
            ab[key]=ab.get(key,0)+1
        rng.shuffle(left); L=len(left)
        par=list(range(k))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        for i in range(0,L,2):
            x=find(left[i]); y=find(left[i+1])
            if x!=y: par[x]=y
        vc={}; ec={}
        for w in range(k):
            r=find(w); vc[r]=vc.get(r,0)+1
        for i in range(0,L,2):
            r=find(left[i]); ec[r]=ec.get(r,0)+1
        if not all(ec.get(r,0)==c for r,c in vc.items()): continue
        npf+=1
        for key,v in ab.items():
            if v>=2: c1+=1            # sum 1_{k>=2}
            c2+=v-1                    # sum (k-1)
            c3+=v*(v-1)/2.0            # sum C(k,2)
        cnt=[0]*k
        for w in left: cnt[w]+=1
        S2=0
        for w in range(k):
            uu=d-cnt[w]; S2+=uu*(uu-1)//2
        sS2+=S2; sS2sq+=S2*S2
    S2m=sS2/npf; v=max(sS2sq/npf-S2m*S2m,0)
    fac=(d-1)/(dm-1)
    return dict(n=n,d=d,k=k,npf=npf,one=c1/npf,kminus1=c2/npf,pair=c3/npf,
                ident=fac*S2m,ident_sem=fac*math.sqrt(v/npf),
                one_sem=math.sqrt(c1/npf),pair_sem=math.sqrt(c3/npf),
                pred_inf=((d-2)**2)/2.0)
out=[]
for (n,d) in ((16,5),(20,6),(48,4)):
    r=measure(n,d,120000 if d<5 else 150000,4242+n)
    out.append(r)
    print('d=%d n=%2d  npf=%6d | sum1_{k>=2}=%.4f  sum(k-1)=%.4f  sumC(k,2)=%.4f+-%.4f | identity(fac*S2)=%.4f+-%.4f | (d-2)^2/2=%.3f'%(
        d,n,r['npf'],r['one'],r['kminus1'],r['pair'],r['pair_sem'],r['ident'],r['ident_sem'],r['pred_inf']))
json.dump(out,open('logs/r1843_abconv.json','w'),indent=1)

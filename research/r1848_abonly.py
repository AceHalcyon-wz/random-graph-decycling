# -*- coding: utf-8 -*-
import sys, math, random
sys.stdout.reconfigure(encoding='utf-8')
def ab_only(n,d,k,rng):
    Astub=list(range(k))*d; Bstub=list(range(k,n))*d
    dm=len(Bstub); rng.shuffle(Bstub); rng.shuffle(Astub)
    ch=Astub[:dm]
    ab={}
    for i in range(dm):
        key=Bstub[i]*k+ch[i]; ab[key]=ab.get(key,0)+1
    return sum(c-1 for c in ab.values() if c>1)
def hyper_ab(n,d,k):
    dk=d*k; m=n-k; km=k*m
    # P(n_ba>=2), n_ba ~ Hypergeom(dk, d, d)
    tot=math.comb(dk,d)
    p=sum(math.comb(d,j)*math.comb(dk-d,d-j) for j in range(2,min(d,d)+1))/tot
    return km*p,p
for (n,d,k) in ((12,4,8),(15,4,10),(18,4,12),(24,4,16)):
    rng=random.Random(5)
    G=400000
    s=sum(ab_only(n,d,k,rng) for _ in range(G))/G
    hy,p=hyper_ab(n,d,k)
    print('n=%d k=%d  MC_AB(no pf)=%.4f  hyper_pred=%.4f (P=%.5f)  diff=%+.2f%%'%(n,k,s,hy,p,100*(s-hy)/hy))

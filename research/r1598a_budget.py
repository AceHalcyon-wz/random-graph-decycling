# -*- coding: utf-8 -*-
# r1598a_budget.py : (A4) budget-coupling kernel. For FIXED (n,d,k,r) and a
# FIXED set-partition (R,S,T,U), sample CM(d) pairings; measure (e1,e2) where
# e1 = edges within R∪S (=G[A1] edge count), e2 = within R∪T. Report
# corr(e1,e2), variances, and means vs closed forms:
#   E[N_XY] = d|X| * d|Y| / (dn-1)   (X != Y)
#   e1 = N_RR+N_RS+N_SS, e2 = N_RR+N_RT+N_TT (N_RR from within-R pairs)
# Cross-check closed-form means exactly; covariance shape vs r.
# Deterministic xorshift; JSON on stdout.
import json

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k

def moments(n,d,k,r,reps=4000,rng=None):
    s=k-r; t=k-r; u=n-2*k+r
    assert u>=0 and r>=0
    # vertex blocks: 0..r-1 = R, r..r+s-1 = S, r+s..r+s+t-1 = T, rest U
    def blk(v):
        if v<r: return 0
        if v<r+s: return 1
        if v<r+s+t: return 2
        return 3
    stubs=[]
    for v in range(n):
        for _ in range(d): stubs.append(v)
    e1s=[]; e2s=[]
    for _ in range(reps):
        perm=stubs[:]
        for i in range(len(perm)-1,0,-1):
            j=rng.below(i+1); perm[i],perm[j]=perm[j],perm[i]
        e1=0; e2=0
        for i in range(0,len(perm),2):
            a,b=blk(perm[i]),blk(perm[i+1])
            if a==0 and b==0: e1+=1; e2+=1
            elif a==0 and b==1 or a==1 and b==0: e1+=1
            elif a==0 and b==2 or a==2 and b==0: e2+=1
            elif a==1 and b==1: e1+=1
            elif a==2 and b==2: e2+=1
        e1s.append(e1); e2s.append(e2)
    m1=sum(e1s)/reps; m2=sum(e2s)/reps
    v1=sum((x-m1)**2 for x in e1s)/reps; v2=sum((x-m2)**2 for x in e2s)/reps
    cv=sum((x-m1)*(y-m2) for x,y in zip(e1s,e2s))/reps
    corr=cv/(v1*v2)**0.5 if v1>0 and v2>0 else None
    # closed-form means: E[e1] = [dk(dk-1)]/(2(dn-1))
    dk=d*k
    cf1=dk*(dk-1)/(2*(d*n-1))
    cf2=cf1
    return dict(m1=m1,m2=m2,cf1=cf1,v1=v1,v2=v2,cov=cv,corr=corr)

def main():
    rng=Rng(20261120)
    out={}
    for (d,k_over_n) in ((4,2/3),(5,0.62156),(6,0.57738)):
        for n in (120,240):
            k=round(k_over_n*n)
            # r from disjoint to k, normalized rc = r/k
            prof={}
            for rc in (0.0,0.2,0.4,0.44,0.5,0.56,0.7,0.85,1.0):
                r=max(0, min(k, int(round(rc*k))))
                if 2*k-r>n: r=2*k-n
                if r<0 or r>k: continue
                m=moments(n,d,k,r,reps=3000,rng=rng)
                prof[round(r/k,3)]=dict(r=r,mean1=round(m['m1'],3),
                    cf1=round(m['cf1'],3),mean_gate=abs(m['m1']-m['cf1'])<0.02*m['cf1'],
                    var1=round(m['v1'],2),cov=round(m['cov'],2),
                    corr=(round(m['corr'],4) if m['corr'] is not None else None))
            out[f'd{d}_n{n}']=dict(k=k,prof=prof)
            print(f'd{d} n{n} k{k}:')
            for rc in sorted(prof):
                p=prof[rc]
                print(f"  r/k={rc}: corr={p['corr']} cov={p['cov']} gate={p['mean_gate']}")
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()

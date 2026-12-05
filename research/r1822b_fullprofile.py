# -*- coding: utf-8 -*-
"""Complete V(t) profile at n=30 (all t) and consistency check with the weighted average."""
import sys, math, random, time, json
from math import factorial, comb
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
from mpmath import mp, mpf, log, loggamma, binomial, exp as mexp
mp.dps=60
exec(open('research/r1820_decouple.py',encoding='utf-8').read().split("out=open('logs/r1820_decouple.jsonl'")[0])
d=4; n=30; m=10
F=series_F(d,400); lU=logU(n,d,F); U=float(mexp(lU))
rows,cum,tot=prep(n,d,m)
rng=random.Random(424242)
prof={}
for t in range(0,m+1):
    cn=two_counts(n,d,m,t)
    G=250000; V=0
    for _ in range(G):
        # reuse main sampler machinery but fixed t: emulate by direct fixed sampling
        R=n-2*m+t
        bl=[list(range(0,R)),list(range(R,R+m-t)),list(range(R+m-t,R+m-t+t)),list(range(R+m-t+t,n))]
        st0=bl[0]*d; st1=bl[1]*d; st2=bl[2]*d; st3=bl[3]*d
        s=sum(c for (j,Rj,c) in cn); y=rng.random()*s; acc=0; j=0
        for (jj,Rj,c) in cn:
            acc+=c
            if y<=acc: j=jj; break
        rng.shuffle(st1); rng.shuffle(st3)
        a1=st1[:j]; a3=st3[:j]; rng.shuffle(a3)
        edges=list(zip(a1,a3))
        bad=st1[j:]+st2+st3[j:]
        rng.shuffle(bad)
        b0=st0[:]; rng.shuffle(b0)
        for i in range(len(bad)): edges.append((bad[i],b0[i]))
        left=b0[len(bad):]; rng.shuffle(left)
        for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
        set0=set(bl[0]); set3=set(bl[3]); set1=set(bl[1])
        mA=[v in set0 or v in set3 for v in range(n)]
        mAp=[v in set0 or v in set1 for v in range(n)]
        V+= (comps_ok(edges,mA,n) and comps_ok(edges,mAp,n))
    Vb=V/G; se=math.sqrt(Vb*(1-Vb)/G)
    Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t); Qn=sum(c for j,Rj,c in cn)
    prof[t]=(Vb,se,Nt*Qn/tot)
    print('t=%2d pi=%.5f V=%.6f+-%.6f C=%.4f+-%.4f'%(t,Nt*Qn/tot,Vb,se,Vb/U/U,se/U/U),flush=True)
w=sum(prof[t][2]*prof[t][0] for t in prof)
wc=sum(prof[t][2]*prof[t][0]/U/U for t in prof)
print('weighted V=%.6f  C_pred=%.4f   (direct measurement earlier: C=1.051+-0.026, Vbar=0.006699)'%(w,wc))

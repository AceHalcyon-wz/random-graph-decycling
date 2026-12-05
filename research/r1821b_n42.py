# -*- coding: utf-8 -*-
"""R1661c: V(t) profile at n=42 (d=4), selected t, to test whether C(t)=V(t)/U^2 stays O(1)."""
import sys, math, random, time, json
from math import factorial, comb
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
from mpmath import mp, mpf, log, loggamma, binomial, exp as mexp
mp.dps=60
src=open('research/r1820_decouple.py',encoding='utf-8').read().split("out=open('logs/r1820_decouple.jsonl'")[0]
exec(src)
d=4; n=42; m=14
F=series_F(d,400); lU=logU(n,d,F); U=float(mexp(lU)); U2=U*U
print('n=%d m=%d U=%.6f'%(n,m,U),flush=True)
rng=random.Random(20261024)
out=open('logs/r1821b_n42.jsonl','w',encoding='utf-8')
for t in (0,2,3,5,7,10):
    cn=two_counts(n,d,m,t)
    G=600000; V=0; tstart=time.time()
    for _ in range(G):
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
    rec=dict(n=n,t=t,tn=t/n,G=G,U=U,V=Vb,seV=se,C=Vb/U2,seC=se/U2,
             lnV_over_n=(math.log(Vb)/n if Vb>0 else None),two_lU_over_n=2*float(lU)/n,dt=time.time()-tstart)
    print(json.dumps(rec,ensure_ascii=False),flush=True)
    out.write(json.dumps(rec)+'\n'); out.flush()
out.close(); print('DONE')

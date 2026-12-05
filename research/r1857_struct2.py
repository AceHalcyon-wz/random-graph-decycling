# -*- coding: utf-8 -*-
import sys, json, math
from fractions import Fraction
from collections import Counter
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('logs/r1852_exact.json'))
print('=== log N_pf linear-in-counts test (no filtering) ===')
for tag in ['4_4','4_5','4_6','3_3','3_4','3_5','3_6']:
    r=D[tag]; d=r['d']; k=r['k']
    rows=[]
    for it in r['detail']:
        cnt=[0]*(d+1)
        for x in it['q']: cnt[x]+=1
        rows.append((cnt,it['npf']))
    zero=sum(1 for c,n in rows if n==0)
    rows=[(c,n) for c,n in rows if n>0]
    X=np.array([[c[j] for j in range(0,d+1)] for c,n in rows],float)
    y=np.array([math.log(n) for c,n in rows],float)
    sol,_,rank,sv=np.linalg.lstsq(X,y,rcond=None)
    resid=y-X@sol
    print('d=%d k=%d nq=%d (zero-npf %d) rank=%d/%d rms=%.5f max=%.4f'%(d,k,len(rows),zero,rank,d+1,float(np.sqrt((resid**2).mean())),float(np.abs(resid).max())))
    if d==3:
        n0=X[:,0]
        print('   n0 range %d..%d ; sd(log npf)=%.4f'%(n0.min(),n0.max(),float(y.std())))
        Xs=np.column_stack([n0,np.ones_like(n0)])
        s2,_,_,_=np.linalg.lstsq(Xs,y,rcond=None)
        r2=y-Xs@s2
        print('   fit log W = c + lam*n0 : lam=%.6f c=%.4f rms=%.6f max=%.5f'%(s2[0],s2[1],float(np.sqrt((r2**2).mean())),float(np.abs(r2).max())))
        for c,n in [(c,n) for c,n in rows][:0]: pass
        # grouped means
        g={}
        for c,n in rows: g.setdefault(c[0],[]).append(math.log(n))
        print('   per-n0 mean log W:', {u:round(float(np.mean(v)),4) for u,v in sorted(g.items())}, 'counts',{u:len(v) for u,v in sorted(g.items())})

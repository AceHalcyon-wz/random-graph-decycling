# -*- coding: utf-8 -*-
import sys, json, math
from fractions import Fraction
from collections import Counter
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

D=json.load(open('logs/r1852_exact.json'))
def law_of(r):
    d=r['d']; k=r['k']; tot=Fraction(0); per=Counter()
    for it in r['detail']:
        w=1
        for qa in it['q']: w*=math.comb(d,qa)
        wt=Fraction(w*it['npf']); tot+=wt
        for qa in it['q']: per[d-qa]+=wt/Fraction(k)
    return {u:per[u]/tot for u in per}, tot

print('=== D: log cnt_pf as function of count vector: rank / residual ===')
for tag in ['4_4','4_5','4_6','3_3','3_4','3_5','3_6']:
    r=D[tag]; d=r['d']; k=r['k']
    rows=[]
    for it in r['detail']:
        if min(it['q'])==0: continue
        if it['npf']==0: continue
        cnt=[0]*(d+1)
        for x in it['q']: cnt[x]+=1
        rows.append((cnt,math.log(it['npf'])))
    X=np.array([[row[0][j] for j in range(0,d+1)] for row in rows],float)
    y=np.array([row[1] for row in rows],float)
    sol,res,rank,sv=np.linalg.lstsq(X,y,rcond=None)
    pred=X@sol; resid=y-pred
    rms=float(np.sqrt((resid**2).mean()))
    print('d=%d k=%d nq=%d rank=%d/%d rms_log_cnt=%.5f max=%.4f'%(d,k,len(rows),rank,d+1,rms,float(np.abs(resid).max())))
    if d==3:
        Xs=np.array([[row[0][0],1.0] for row in rows]); sol2,_,_,_=np.linalg.lstsq(Xs,y,rcond=None)
        res2=y-Xs@sol2
        print('   d=3 one-dim fit: log W = c + lam*n0 : lam=%.6f  rms=%.6f max=%.5f'%(sol2[0],float(np.sqrt((res2**2).mean())),float(np.abs(res2).max())))

print()
print('=== F: exact E[AB|pf] ===')
def C(n,rr):
    if rr<0 or n<rr: return 0
    return math.comb(int(n),int(rr))
for tag in ['4_4','4_6','3_6']:
    r=D[tag]; d=r['d']; k=r['k']
    m=k*(d-2)/d; dm=d*m
    if abs(m-round(m))>1e-9: print('d=%d k=%d m non-integer'%(d,k)); continue
    m=int(round(m)); dm=d*m
    law,tot=law_of(r)
    def term(u):
        return k*m*(1-C(dm-u,d)/C(dm,d)-u*C(dm-u,d-1)/C(dm,d))
    E=sum(float(law[u])*term(u) for u in law)
    print('d=%d k=%d m=%d  exact E[AB|pf]=%.6f  asym (d-2)^2/2=%.4f  ratio %.4f'%(d,k,m,E,(d-2)**2/2,E/((d-2)**2/2)))
    print('   u-law exact:',{u:round(float(law[u]),6) for u in sorted(law)})
    print('   term per u:',{u:round(term(u),4) for u in sorted(law)})

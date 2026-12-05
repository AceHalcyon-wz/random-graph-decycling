# -*- coding: utf-8 -*-
import sys, json, math
from fractions import Fraction
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1845_pred import moments

D=json.load(open('logs/r1852_exact.json'))
print('=== exact vs marked EGF ===')
egf={}
for tag,r in D.items():
    k=r['k']; d=r['d']
    if d not in egf: egf[d]=moments(d,max(20,k+2))
    m=egf[d][k]
    print('d=%d k=%d ELD exact %.6f  EGF %.6f  diff %+.2e | EL %.6f/%.6f  ED %.6f/%.6f'%(
        d,k,r['ELD'],m['EL']+m['ED'],r['ELD']-(m['EL']+m['ED']),r['EL'],m['EL'],r['ED'],m['ED']))

print()
print('=== exact pf-conditioned u law (Fractions) ===')
def exact_law(r):
    d=r['d']; k=r['k']
    num=Fraction(0)
    per=Counter()   # u -> Fraction mass
    tot=Fraction(0)
    for it in r['detail']:
        w=1
        for qa in it['q']: w*=math.comb(d,qa)
        wt=Fraction(w*it['npf'])
        tot+=wt
        for qa in it['q']: per[d-qa]+=wt/Fraction(k)
    law={u:per[u]/tot for u in per}
    return law,tot
for tag in ['4_3','4_4','4_5','4_6','3_3','3_4','3_5','3_6']:
    if tag not in D: continue
    r=D[tag]; d=r['d']; k=r['k']
    law,tot=exact_law(r)
    lim={3:Fraction(1,4),4:Fraction(1,27)}[d] if d==4 else Fraction(1,4)
    print('d=%d k=%d tot=%s'%(d,k,tot))
    for u in sorted(law):
        print('   u=%d  %s = %.6f   limit %s  dev %+.5f'%(u,law[u],float(law[u]),
              {4:Fraction(1,27) if u==0 else (Fraction(6,27) if u==1 else (Fraction(12,27) if u==2 else Fraction(8,27))) for _ in [0]} if d==4 else Fraction(1,2), 0.0))

print()
print('=== d=3 candidate closed form (k-1)/(4k-3) ===')
for k in [3,4,5,6]:
    if '3_%d'%k not in D: continue
    r=D['3_%d'%k]; law,tot=exact_law(r)
    cand=Fraction(k-1,4*k-3)
    print('k=%d  P(u=0)=%s  cand=%s  equal=%s | P(u=1)=%s cand=%s equal=%s'%(
        k,law[Fraction(0)] if Fraction(0) in law else law[0],cand,law.get(0)==cand,
        law.get(1),Fraction(2*k-1,4*k-3),law.get(1)==Fraction(2*k-1,4*k-3)))

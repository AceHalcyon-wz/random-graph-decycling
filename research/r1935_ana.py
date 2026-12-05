# -*- coding: utf-8 -*-
import json,sys
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open(r'D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json',encoding='utf-8'))
print('=== d=4 : law check ===')
rows=[e for e in D if e['d']==4]
C=[]; W=[]
for e in rows:
    n=e['n']; r=e['ratio']; se=e['sem']; c=(r-1)*n**0.5; semc=se*n**0.5
    C.append(c); W.append(1/semc**2)
    print(' n=%2d G=%4d EX=%8.2f ratio-1=%.5f  C=(r-1)sqrt n=%.4f +- %.4f  1/EX=%.5f diag=%.5f'%(
        n,e['G'],e['EX'],r-1,c,semc,1/e['EX'],e['ch']['diag']))
m=sum(c*w for c,w in zip(C,W))/sum(W); se=1/sum(W)**0.5
chi=sum((c-m)**2*w for c,w in zip(C,W))
print('weighted C=%.4f +- %.4f  chi2=%.2f/%d'%(m,se,chi,len(C)-1))
print()
print('=== d=4 : profile p_s (core depletion) ===')
for e in rows:
    n=e['n']; k=e['k']
    if n not in (24,30,36): continue
    M={int(s):v for s,v in e['M'].items()}; w={int(s):v for s,v in e['w'].items()}
    p={s:M[s]/w[s] for s in M if w.get(s,0)>0}
    mu=e['mu']; sd=e['sd']
    core=[s for s in p if abs(s-mu)<=2*sd]
    print(' n=%d k=%d mu=%.2f sd=%.2f  p_core_min=%.3f  p at mode=%s'%(
        n,k,mu,sd,min(p[s] for s in core) if core else float('nan'),
        ['%d:%.3f'%(s,p[s]) for s in sorted(p) if abs(s-mu)<=1]))
    print('    tail: p(k-2)=%.1f p(k-1)=%.1f p(k)=%.1f  (w(k-1)=%.2e)'%(
        p.get(k-2,float('nan')),p.get(k-1,float('nan')),p.get(k,float('nan')),w.get(k-1,0)))
print()
print('=== d=3 ===')
for e in [x for x in D if x['d']==3]:
    n=e['n'];r=e['ratio'];se=e['sem']
    print(' n=%2d G=%4d EX=%8.2f ratio-1=%.5f +- %.5f  (r-1)sqrt n=%.4f'%(n,e['G'],e['EX'],r-1,se,(r-1)*n**0.5))

# -*- coding: utf-8 -*-
import json,sys
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open(r'D:/Users/15272/Desktop/AI4MATH/logs/r1930_olap.json',encoding='utf-8'))
print(' n  d    EX     ratio      C_n=ratio*sqrt(n)  C=0.204/sqrt(n)')
for e in D:
    n,d,k=e['n'],e['d'],e['k']; EX=e['EX']
    M={int(s):v for s,v in e['M'].items()}; w={int(s):v for s,v in e['w'].items()}
    tot=sum(M.values())
    # baseline stats under w
    mu=sum(s*w[s] for s in w); var=sum((s-mu)**2*w[s] for s in w); sd=var**0.5
    diag=M.get(k,0.0)-w.get(k,0.0)
    neardiag=sum(M.get(s,0.0)-w.get(s,0.0) for s in range(k-4,k))
    core=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)<=2*sd and s<k-4)
    far=sum(M.get(s,0.0)-w.get(s,0.0) for s in w if abs(s-mu)>2*sd and s<k-4)
    print('%3d %2d %9.2f %9.6f %9.4f %9.4f | diag %+8.5f neardiag %+8.5f core %+8.5f far %+8.5f  mu=%.2f sd=%.2f'%(
        n,d,EX,tot,tot*(n**0.5),0.2039/(n**0.5),diag,neardiag,core,far,mu,sd))
print()
print('profile p_s=M_s/w_s for n=42 and n=36 (d=4):')
for e in D:
    n,d,k=e['n'],e['d'],e['k']
    if (n,d) not in [(42,4),(36,4),(30,4)]: continue
    M={int(s):v for s,v in e['M'].items()}; w={int(s):v for s,v in e['w'].items()}
    mu=sum(s*w[s] for s in w); sd=(sum((s-mu)**2*w[s] for s in w))**0.5
    print(' n=%d k=%d mu=%.2f sd=%.2f'%(n,k,mu,sd))
    row=[]
    for s in sorted(M):
        row.append('%d:%.3f'%(s,M[s]/w[s] if w.get(s) else 0))
    print('  ',' '.join(row))

# -*- coding: utf-8 -*-
import json,sys
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open(r'D:/Users/15272/Desktop/AI4MATH/logs/r1930_olap.json',encoding='utf-8'))
print(' n  d   EX     ratio    cross    diag     peak(s<k)  s*    p*      spread(window)')
for e in D:
    n,d,k=e['n'],e['d'],e['k']; EX=e['EX']
    M={int(s):v for s,v in e['M'].items()}; w={int(s):v for s,v in e['w'].items()}
    diag=M.get(k,0.0); wk=w.get(k,0.0)
    cross=sum(M[s]-w[s] for s in M if s<k)-sum(w[s] for s in w if s not in M or s>=k)*0+ (0.0)
    # cross = sum over s<k of (M_s - w_s)
    cross=sum((M[s]-w[s]) for s in sorted(M) if s<k)
    tot=sum(M.values())
    p={s:M[s]/w[s] for s in M if s<k and w.get(s,0)>0}
    if p:
        sst=max(p,key=lambda s:p[s])
        # window: weighted std of s under M (s<k)
        m2=sum(s*M[s] for s in M if s<k)/sum(M[s] for s in M if s<k)
        var=sum((s-m2)**2*M[s] for s in M if s<k)/sum(M[s] for s in M if s<k)
        print('%3d %2d %8.2f %8.5f %8.5f %8.5f  %5d %10.4f   sd=%.3f (sqrt? %.3f)'%(
            n,d,EX,tot,cross,diag,sst,p[sst],var**0.5,(n*0.25)**0.5))
    else:
        print('%3d %2d %8.2f %8.5f %8.5f %8.5f  --'%(n,d,EX,tot,cross,diag))

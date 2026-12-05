# -*- coding: utf-8 -*-
"""R1696 (f): two-exponent law (fixed l vs aggregate), boundary-layer collapse, filter invariance."""
import sys, json, math
from math import log, exp
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
CD={4:0.17441604792151555,3:0.3465741087550636}
def allpt(d,n):
    k=int(round(n*d/(2*d-2)))
    lnE=[ln_E(k,d,n,L) for L in range(3,k+1)]
    mx=max(lnE); E=[exp(x-mx) for x in lnE]; tot=sum(E); sh=[e/tot for e in E]
    return k,lnE,mx+log(tot),sh
print('=== (1) fixed-l law: ln E Y_l - c_d n + ln n  (should be O(1)) ===')
for d,ns in ((4,[240,480,720,1440,2880]),(3,[200,400,800])):
    for n in ns:
        k,lnE,lnEX,sh=allpt(d,n)
        vals=[]
        for L in (3,4,5,6,8,10,15,20,30,50):
            if L-3<len(lnE): vals.append('%d:%.3f'%(L,lnE[L-3]-CD[d]*n+log(n)))
        print('d=%d n=%4d  lnEX-cn=%.3f  | '%(d,n,lnEX-CD[d]*n)+' '.join(vals))
print()
print('=== (2) collapse: share_l * sqrt(n) vs x=l/sqrt(n) ===')
for d,ns in ((4,[240,480,960,1920,2880]),(3,[200,400,800])):
    tabs=[]
    for n in ns:
        k,lnE,lnEX,sh=allpt(d,n)
        tabs.append((n,sh))
    xs_list=sorted(set([round((L)/math.sqrt(n),3) for n,sh in tabs for L in range(3,3+len(sh)) if L<=60]))
    # print columns for a common grid of x
    grid=[0.2,0.4,0.6,0.8,1.0,1.2,1.5,2.0,2.5,3.0]
    print(' d=%d   x   '%d+' '.join('n=%-7d'%n for n,sh in tabs))
    for x in grid:
        row=[]
        for n,sh in tabs:
            L=int(round(x*math.sqrt(n)))
            L=max(3,min(3+len(sh)-1,L))
            row.append(sh[L-3]*math.sqrt(n))
        print('      %4.1f '%x+' '.join('%8.4f'%v for v in row))
print()
print('=== (3) filter factor f_l = Y_simple/Y_CM  (r1983) ===')
S=json.load(open('logs/r1983_carriers.json'))
for rec in S:
    n,dd,k=rec['n'],rec['d'],rec['k']
    cm=[exp(ln_E(k,dd,n,L)) for L in range(3,k+1)]
    sm=rec['Y'][:k-2]
    fs=[(s/c) for c,s,L in zip(cm,sm,range(3,k+1)) if c>1e-9 and s>0 and L<=10]
    tot=sum(sm)/sum(cm)
    print('d=%d n=%2d  fbar(total)=%.3f   f_l(l=3..10)=%s'%(dd,n,tot,' '.join('%.2f'%f for f in fs)))

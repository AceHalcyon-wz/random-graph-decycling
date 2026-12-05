# -*- coding: utf-8 -*-
"""R1696 (i): assemble final numbers for the writeup."""
import sys, json, math
from math import log, exp, sqrt
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def allpt(d,n):
    k=int(round(n*d/(2*d-2)))
    lnE=[ln_E(k,d,n,L) for L in range(3,k+1)]
    mx=max(lnE); E=[exp(x-mx) for x in lnE]; tot=sum(E); sh=[e/tot for e in E]
    return k,lnE,mx+log(tot),sh
def fit2(ns,ys):
    m=len(ns); ax=sum(log(n) for n in ns)/m; ay=sum(log(y) for y in ys)/m
    sxx=sum((log(n)-ax)**2 for n in ns); sxy=sum((log(n)-ax)*(log(y)-ay) for n,y in zip(ns,ys))
    a=sxy/sxx; b=ay-a*ax
    return a,b,sqrt(sum((log(y)-(a*log(n)+b))**2 for n,y in zip(ns,ys))/m)
rep={}
for d,ns in ((4,[12,15,18,21,24,27,30,33,36,39,45,48,60,72,90,120,180,240,360,480,720,960,1440,2160,2880]),
             (3,[12,16,20,24,28,32,40,48,60,80,100,120,160,200,240,320,400,480,640,800])):
    rows=[allpt(d,n) for n in ns]
    neff=[1.0/sum(x*x for x in r[3]) for r in rows]
    print('=== d=%d ==='%d)
    print('  n     k     lnEX1      share3     N_eff    N_eff/sqrt(n)')
    for n,r,q in zip(ns,rows,neff):
        print('%5d %5d  %9.4f  %.6f  %8.3f  %8.4f'%(n,r[0],r[2],r[3][0],q,q/sqrt(n)))
    big=[i for i,n in enumerate(ns) if n>=120]
    nsub=[ns[i] for i in big]
    for nm,f in (('share_3',lambda r:r[3][0]),('share_4',lambda r:r[3][1]),('sum2',lambda r:sum(x*x for x in r[3])),('N_eff',lambda r:1.0/sum(x*x for x in r[3]))):
        a,b,rms=fit2(nsub,[f(rows[i]) for i in big])
        # local slope largest interval
        i0,i1=big[-2],big[-1]
        loc=-(log(f(rows[i1]))-log(f(rows[i0])))/(log(ns[i1])-log(ns[i0]))
        print('  %-8s fit a=%+.4f (rms %.4f)  local(largest) %+.4f'%(nm,a,rms,loc))
    rep[d]=dict(ns=ns,n_eff=neff,share3=[r[3][0] for r in rows],lnEX=[r[2] for r in rows])
# simple vs CM N_eff
print('=== simple vs CM N_eff (r1983) ===')
S=json.load(open('logs/r1983_carriers.json'))
for rec in S:
    n,dd,k=rec['n'],rec['d'],rec['k']
    Y=rec['Y']; tot=sum(Y); sh=[y/tot for y in Y]
    s2=sum(x*x for x in sh); neff_s=1/s2
    kk,lnE,lnEX,shc=allpt(dd,n)
    neff_c=1.0/sum(x*x for x in shc)
    print('d=%d n=%2d  N_eff_simple=%6.2f  N_eff_CM=%6.2f  ratio=%.3f  (sqrt n=%.1f)'%(dd,n,neff_s,neff_c,neff_s/neff_c,sqrt(n)))
json.dump({str(k):{kk:vv for kk,vv in v.items()} for k,v in rep.items()},open('logs/r2059_final.json','w'))

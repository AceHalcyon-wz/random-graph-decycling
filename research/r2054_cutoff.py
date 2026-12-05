# -*- coding: utf-8 -*-
"""R1696 (d): carrier length cutoff from the exact closed form: saddle point of ln E Y_l,
plus refined exponents on large n."""
import sys, json, math
from math import log, exp, lgamma
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E, logcomb, lfact, log_dbld
def prof(d,n):
    k=int(round(n*d/(2*d-2)))
    lnE=[ln_E(k,d,n,L) for L in range(3,k+1)]
    return k,lnE
def stats(d,n):
    k,lnE=prof(d,n)
    mx=max(lnE); E=[exp(x-mx) for x in lnE]; tot=sum(E); sh=[e/tot for e in E]
    imax=lnE.index(mx)
    s2=sum(x*x for x in sh)
    return dict(n=n,k=k,sh=sh,lnE=lnE,mx=mx,s2=s2,neff=1/s2,lstar=3+imax,ex1=math.log(tot)+mx)
def fit(xs,ys):
    m=len(xs); ax=sum(log(x) for x in xs)/m; ay=sum(log(y) for y in ys)/m
    sxx=sum((log(x)-ax)**2 for x in xs); sxy=sum((log(x)-ax)*(log(y)-ay) for x,y in zip(xs,ys))
    b=sxy/sxx; a=ay-b*ax
    return b,a,max(abs(log(y)-(a+b*log(x))) for x,y in zip(xs,ys))
out={}
for d,ns in ((4,[120,180,240,360,480,720,960,1440,2160,2880]),(3,[120,160,200,240,320,400,480,640,800])):
    rows=[stats(d,n) for n in ns]
    print('=== d=%d ==='%d)
    print('  n     k    l*(saddle)  share3      share4     sum2      neff     lnEX1')
    for r in rows:
        print('%5d %5d %8d  %.6f  %.6f  %.6f  %7.3f  %9.3f'%(r['n'],r['k'],r['lstar'],r['sh'][0],r['sh'][1],r['s2'],r['neff'],r['ex1']))
    xs=[r['n'] for r in rows]
    for key,f in (('share_3',lambda r:r['sh'][0]),('share_4',lambda r:r['sh'][1]),('sum2',lambda r:r['s2']),
                  ('neff',lambda r:r['neff']),('lstar',lambda r:r['lstar']),('EX1',lambda r:r['ex1'] if False else math.exp(r['ex1']))):
        b,a,mr=fit(xs,[f(r) for r in rows]); print('  %-8s slope %+.4f  int %+.4f  maxres %.3f'%(key,b,a,mr))
    out[d]=[{kk:(vv if kk!='lnE' else None) for kk,vv in r.items()} for r in rows]
json.dump({str(k):v for k,v in out.items()},open('logs/r2054_cutoff.json','w'))

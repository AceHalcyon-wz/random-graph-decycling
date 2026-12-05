# -*- coding: utf-8 -*-
"""R1696 (g): final exponents with the exact c_d pinned; store json."""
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
def fit_alpha(ns,ys,c):
    # ln y = c n - a ln n + b
    m=len(ns)
    xs=[(-log(n)) for n in ns]; zs=[y-c*n for n,y in zip(ns,ys)]
    mx=sum(xs)/m; mz=sum(zs)/m
    sxx=sum((x-mx)**2 for x in xs); sxz=sum((x-mx)*(z-mz) for x,z in zip(xs,zs))
    a=sxz/sxx; b=mz-a*mx
    rms=math.sqrt(sum((z-(a*x+b))**2 for x,z in zip(xs,zs))/m)
    return a,b,rms
out={}
for d,ns in ((4,[120,180,240,360,480,720,960,1440,2160,2880]),(3,[120,160,200,240,320,400,480,640,800])):
    c=CD[d]; rows=[allpt(d,n) for n in ns]
    ex=[r[2] for r in rows]
    a_agg,b_agg,rms=fit_alpha(ns,ex,c)
    res={'c':c,'a_agg':a_agg,'b_agg':b_agg,'rms_agg':rms,'pts':[]}
    print('=== d=%d  c=%.6f ==='%(d,c))
    print('  aggregate: ln EX1 = c n - %.4f ln n + %.4f  (rms %.4f)'%(a_agg,b_agg,rms))
    for L in (3,4,5,6,8,10,15,20):
        ys=[r[1][L-3] for r in rows if L-3<len(r[1])]
        if len(ys)<len(ns): nsub=ns[:len(ys)]
        else: nsub=ns
        a,b,rm=fit_alpha(nsub,ys,c)
        print('   fixed l=%2d: a=%.4f  b=%.4f  rms %.4f'%(L,a,b,rm))
        res['pts'].append(dict(L=L,a=a,b=b,rms=rm))
    # local exponents at the top end
    def sl(i0,i1,f): return -(log(f(rows[i1]))-log(f(rows[i0])))/ (log(ns[i1])-log(ns[i0]))
    print('   local slope share_3 top: %.4f ; share_4: %.4f ; sum2: %.4f'%(
        sl(len(ns)-2,len(ns)-1,lambda r:r[3][0]), sl(len(ns)-2,len(ns)-1,lambda r:r[3][1]),
        sl(len(ns)-2,len(ns)-1,lambda r:sum(x*x for x in r[3]))))
    out[d]=res
json.dump({str(k):v for k,v in out.items()},open('logs/r2056_exponents.json','w'))

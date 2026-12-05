# -*- coding: utf-8 -*-
"""R1696 (c): exponents + scaling collapse of the carrier-length distribution.
CM closed form (exact) vs simple-graph data (r1983)."""
import sys, json, math
from math import log, exp, lgamma
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E, logcomb, lfact, log_dbld
def shares(d,n,ellmax=None):
    k=int(round(n*d/(2*d-2)))
    Lmax=k if ellmax is None else min(k,ellmax)
    lnE=[ln_E(k,d,n,L) for L in range(3,Lmax+1)]
    mx=max(lnE); E=[exp(x-mx) for x in lnE]; tot=sum(E)
    return k,[e/tot for e in E]
def fit_exp(xs,ys):
    m=len(xs); mx=sum(log(x) for x in xs)/m; my=sum(log(y) for y in ys)/m
    sxx=sum((log(x)-mx)**2 for x in xs); sxy=sum((log(x)-mx)*(log(y)-my) for x,y in zip(xs,ys))
    b=sxy/sxx; a=my-b*mx
    res=[log(y)-(a+b*log(x)) for x,y in zip(xs,ys)]
    return b,a,max(abs(r) for r in res)
# ---- CM side
print('=== CM exponents (n window W) ===')
for d,ns in ((4,[120,180,240,360,480,720,960,1440]),(3,[120,160,200,240,320,400])):
    tab={}
    for n in ns:
        k,sh=shares(d,n)
        tab[n]=(k,sh,sum(x*x for x in sh))
    print('d=%d'%d)
    for idx in (0,1,2):
        xs=[n for n in ns]; ys=[tab[n][1][idx] for n in ns]
        b,a,mr=fit_exp(xs,ys); print('   share_%d slope %.4f  intercept %.4f  maxres %.3f'%(3+idx,b,a,mr))
    xs=[n for n in ns]; ys=[tab[n][2] for n in ns]
    b,a,mr=fit_exp(xs,ys); print('   sumshare2 slope %.4f  int %.4f  maxres %.3f'%(b,a,mr))
    ys=[1.0/tab[n][2] for n in ns]
    b2,a2,mr2=fit_exp(xs,ys); print('   N_eff slope %.4f'%b2)
# ---- collapse test: share_l * n^c vs l/sqrt(n)
print('=== collapse: choose c from share_3 fit, theta=2c-p ===')
for d,ns in ((4,[240,480,960,1440,2880]),(3,[200,240,320,400,480,640])):
    NS=[n for n in ns if (n*0+1)]
    graw=[]
    for n in NS:
        k,sh=shares(d,n)
        graw.append((n,k,sh))
    fin=[g for g in graw if g[2]]
    xs=[g[0] for g in fin]
    c=fit_exp(xs,[g[2][0] for g in fin])[0]
    p=fit_exp(xs,[sum(x*x for x in g[2]) for g in fin])[0]
    theta=2*c-p
    print('d=%d: c=%.4f p=%.4f theta=2c-p=%.4f'%(d,-c,-p,theta if False else -theta*0+ ( (-p) - 2*(-c) )))
    print('   (theta = %+.4f  -> l* ~ n^%.3f)'%((p-2*c) if False else (p-2*c), -(p-2*c)))
json.dump({},open('logs/r2053_dummy.json','w'))

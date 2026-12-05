# -*- coding: utf-8 -*-
"""R1696 (j): universality of the carrier-length law at d=5,6 (rate c_d<0, family exponentially small)."""
import sys, json, math
from math import log, exp, sqrt
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def allpt(d,n):
    k=int(round(n*d/(2*d-2)))
    lnE=[ln_E(k,d,n,L) for L in range(3,k+1)]
    mx=max(lnE); E=[exp(x-mx) for x in lnE]; tot=sum(E)
    if tot==0 or not math.isfinite(mx): return None
    sh=[e/tot for e in E]
    return k,lnE,mx+log(tot),sh
def fit3(ns,ys):
    m=len(ns); A=[[n,-log(n),1.0] for n in ns]
    M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(3)] for i in range(3)]
    v=[sum(A[k][i]*ys[k] for k in range(m)) for i in range(3)]
    MM=[row[:]+[v[i]] for i,row in enumerate(M)]
    for i in range(3):
        p=max(range(i,3),key=lambda r:abs(MM[r][i])); MM[i],MM[p]=MM[p],MM[i]
        for r in range(3):
            if r!=i:
                f=MM[r][i]/MM[i][i]
                for c in range(i,4): MM[r][c]-=f*MM[i][c]
    sol=[MM[i][3]/MM[i][i] for i in range(3)]
    res=[y-(sol[0]*n-sol[1]*log(n)+sol[2]) for n,y in zip(ns,ys)]
    return sol[0],sol[1],sol[2],sqrt(sum(r*r for r in res)/m)
def fit2(ns,ys):
    m=len(ns); ax=sum(log(n) for n in ns)/m; ay=sum(log(y) for y in ys)/m
    sxx=sum((log(n)-ax)**2 for n in ns); sxy=sum((log(n)-ax)*(log(y)-ay) for n,y in zip(ns,ys))
    a=sxy/sxx; b=ay-a*ax
    return a,sqrt(sum((log(y)-(a*log(n)+b))**2 for n,y in zip(ns,ys))/m)
for d in (5,6):
    ns=[n for n in range(120,821,40) if (n*d)%(2*d-2)==0]
    rows=[]
    for n in ns:
        r=allpt(d,n)
        if r is None: continue
        rows.append((n,r))
    ns=[x[0] for x in rows]; rs=[x[1] for x in rows]
    print('=== d=%d  (%d pts: %d..%d) ==='%(d,len(ns),ns[0],ns[-1]))
    for what,fn in (('agg',lambda r:r[2]),('l=3',lambda r:r[1][0]),('l=4',lambda r:r[1][1]),('l=5',lambda r:r[1][2]),('l=6',lambda r:r[1][3])):
        if what!='agg' and len(rs[0][1])<int(what[2:]): continue
        c,a,b,rms=fit3(ns,[fn(r) for r in rs])
        print('  %-5s c=%+.6f a=%+.4f rms=%.5f'%(what,c,a,rms))
    for nm,fn in (('share3',lambda r:r[3][0]),('share4',lambda r:r[3][1]),('sum2',lambda r:sum(x*x for x in r[3])),('N_eff',lambda r:1.0/sum(x*x for x in r[3]))):
        a,rms=fit2(ns,[fn(r) for r in rs])
        i0,i1=len(ns)-2,len(ns)-1
        loc=-(log(fn(rs[i1]))-log(fn(rs[i0])))/(log(ns[i1])-log(ns[i0]))
        print('  %-7s a=%+.4f (rms %.4f) local %+.4f   N_eff/sqrt(n) at end: %.4f'%(nm,a,rms,loc,(1.0/sum(x*x for x in rs[-1][3]))/sqrt(ns[-1])))
    print('  N_eff/sqrt(n) series:',' '.join('%.3f'%((1.0/sum(x*x for x in r[3]))/sqrt(n)) for n,r in rows[:12]))

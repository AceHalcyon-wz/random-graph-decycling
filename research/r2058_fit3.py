# -*- coding: utf-8 -*-
"""R1696 (h): joint 3-parameter fits ln E = c n - a ln n + b (c free) for aggregate and fixed l."""
import sys, json, math
from math import log, exp
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def allpt(d,n):
    k=int(round(n*d/(2*d-2)))
    lnE=[ln_E(k,d,n,L) for L in range(3,k+1)]
    mx=max(lnE); E=[exp(x-mx) for x in lnE]; tot=sum(E); sh=[e/tot for e in E]
    return k,lnE,mx+log(tot),sh
def fit3(ns,ys):
    # solve least squares for ln y = c n - a ln n + b via normal equations on (n, -ln n, 1)
    A=[[n,-log(n),1.0] for n in ns]; b=[y for y in ys]
    m=len(ns)
    # normal equations 3x3
    M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(3)] for i in range(3)]
    v=[sum(A[k][i]*b[k] for k in range(m)) for i in range(3)]
    # solve
    import copy
    MM=[row[:]+[v[i]] for i,row in enumerate(M)]
    for i in range(3):
        p=max(range(i,3),key=lambda r:abs(MM[r][i])); MM[i],MM[p]=MM[p],MM[i]
        for r in range(3):
            if r!=i:
                f=MM[r][i]/MM[i][i]
                for c in range(i,4): MM[r][c]-=f*MM[i][c]
    sol=[MM[i][3]/MM[i][i] for i in range(3)]
    res=[y-(sol[0]*n-sol[1]*log(n)+sol[2]) for n,y in zip(ns,ys)]
    rms=math.sqrt(sum(r*r for r in res)/m)
    return sol[0],sol[1],sol[2],rms,max(abs(r) for r in res)
out={}
for d,ns in ((4,[120,180,240,360,480,720,960,1440,2160,2880]),(3,[120,160,200,240,320,400,480,640,800])):
    rows=[allpt(d,n) for n in ns]
    print('=== d=%d ==='%d)
    c,a,b,rms,mx=fit3(ns,[r[2] for r in rows])
    print('  aggregate : c=%.6f a=%.4f b=%.4f rms=%.5f max=%.5f'%(c,a,b,rms,mx))
    agg=(c,a)
    for L in (3,4,5,6,8,10,15,20,30):
        ys=[r[1][L-3] for r in rows if len(r[1])>L-3]
        if len(ys)<len(ns): continue
        c2,a2,b2,r2,m2=fit3(ns,ys)
        print('  l=%2d      : c=%.6f a=%.4f b=%.4f rms=%.5f  | a-a_agg=%.4f'%(L,c2,a2,b2,r2,a2-agg[1]))
        out.setdefault(str(d),[]).append(dict(L=L,c=c2,a=a2,b=b2,rms=r2))
    out.setdefault(str(d),[]).append(dict(L=0,c=c,a=a,b=b,rms=rms))
json.dump(out,open('logs/r2057_fit3.json','w'))

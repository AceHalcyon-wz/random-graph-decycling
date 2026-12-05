# -*- coding: utf-8 -*-
import sys, math, json
sys.path.insert(0,'research')
from r2005_cmformula_fixed import EX_l
def series(d,ns):
    rows=[]
    for n in ns:
        k=n*d//(2*d-2); per=[EX_l(d,n,L) for L in range(1,k+1)]
        rows.append((n,k,sum(per),sum(per[:2]),sum(per[2:])))
    return rows
def wfit(rows):
    # ln single = a n + b ln n + c by least squares
    import itertools
    xs=[[r[0], math.log(r[0]), 1.0] for r in rows]; ys=[math.log(r[2]) for r in rows]
    m=len(xs); A=[[sum(xs[i][p]*xs[i][q] for i in range(m)) for q in range(3)] for p in range(3)]
    b=[sum(xs[i][p]*ys[i] for i in range(m)) for p in range(3)]
    # solve 3x3
    import copy
    M=[row[:]+[b[i]] for i,row in enumerate(A)]
    for c in range(3):
        p=max(range(c,3),key=lambda r:abs(M[r][c])); M[c],M[p]=M[p],M[c]
        for r in range(3):
            if r!=c:
                f=M[r][c]/M[c][c]
                for cc in range(c,4): M[r][cc]-=f*M[c][cc]
    sol=[M[i][3]/M[i][i] for i in range(3)]
    res=[ys[i]-sum(sol[p]*xs[i][p] for p in range(3)) for i in range(m)]
    rms=math.sqrt(sum(r*r for r in res)/m)
    return sol,rms
out={}
for d,ns,ref in ((4,list(range(30,181,6)),0.1708),(3,list(range(24,121,8)),0.3390)):
    rows=series(d,ns); out[d]=(rows,)
    for lo in (ns[0], 60 if d==4 else 48):
        sub=[r for r in rows if r[0]>=lo]
        (a,b,c),rms=wfit(sub)
        print('d=%d n>=%3d: ln single = %.5f n + %.4f ln n + %.3f (rms %.5f) -> ref h_pf=%.4f diff=%+.4f'%(d,lo,a,b,c,rms,ref,a-ref))
    # also two param fit an+c
    sub=[r for r in rows if r[0]>=ns[0]]
    m=len(sub); sx=sum(r[0] for r in sub); sy=sum(math.log(r[2]) for r in sub)
    sxx=sum(r[0]**2 for r in sub); sxy=sum(r[0]*math.log(r[2]) for r in sub)
    a2=(m*sxy-sx*sy)/(m*sxx-sx*sx); c2=(sy-a2*sx)/m
    res=[math.log(r[2])-(a2*r[0]+c2) for r in sub]
    print('   two-param: a=%.5f c=%.3f rms=%.5f'%(a2,c2,math.sqrt(sum(x*x for x in res)/m)))
    print('   last points ln/n: '+' '.join('%d:%.5f'%(r[0],math.log(r[2])/r[0]) for r in rows[-4:]))
json.dump({str(d):out[d][0] for d in out},open('logs/r2007_rates.json','w'))

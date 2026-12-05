# -*- coding: utf-8 -*-
import sys, json
sys.path.insert(0,'research')
from r2008_set import solve
from mpmath import mpf, log
res={}
for d,ns in ((4,list(range(12,601,24))),(3,list(range(16,481,16)))):
    rows=[]
    for n in ns:
        k,lnEX,Bk=solve(d,n); rows.append((n,k,float(lnEX)))
    res[str(d)]=rows
    print('d=%d last: '%d+' '.join('%d:%.5f'%(n,l/n) for n,k,l in rows[-5:]))
# fit lnEX = A n - B ln n + C
def fit(rows,sig=None):
    import math
    xs=[[r[0], -math.log(r[0]), 1.0] for r in rows]; ys=[r[2] for r in rows]
    m=len(xs); A=[[sum(xs[i][p]*xs[i][q] for i in range(m)) for q in range(3)] for p in range(3)]
    b=[sum(xs[i][p]*ys[i] for i in range(m)) for p in range(3)]
    M=[row[:]+[b[i]] for i,row in enumerate(A)]
    for c in range(3):
        p=max(range(c,3),key=lambda r:abs(M[r][c])); M[c],M[p]=M[p],M[c]
        for r in range(3):
            if r!=c:
                f=M[r][c]/M[c][c]
                for cc in range(c,4): M[r][cc]-=f*M[c][cc]
    sol=[M[i][3]/M[i][i] for i in range(3)]
    rr=[ys[i]-sum(sol[p]*xs[i][p] for p in range(3)) for i in range(m)]
    rms=(sum(x*x for x in rr)/m)**0.5
    return sol,rms
for d in (4,3):
    rows=res[str(d)]
    for lo in (rows[0][0], 200 if d==4 else 160):
        sub=[r for r in rows if r[0]>=lo]
        (A,B,C),rms=fit(sub)
        print('d=%d n>=%3d  lnEX = %.5f n - %.4f ln n + %.3f   rms %.5f'%(d,lo,A,B,C,rms))
json.dump(res,open('logs/r2009_setrate.json','w'))

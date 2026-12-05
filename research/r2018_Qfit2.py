# -*- coding: utf-8 -*-
# r2018_Qfit2.py : 用正确方差 sqrt(ratio-1)/sqrt(G) 重做 Q(n) 拟合
import json, math, sys
sys.path.insert(0,'research')
from r2008_set import solve
from mpmath import exp as wexp, mpf
# d=4 简单图 pf 一阶矩与 ratio-1、G（R1676/R1683 家族）
dat=[(12,9.93,0.0625,293),(15,16.70,0.0565,299),(18,27.64,0.0509,199),(21,46.19,0.0438,99),
     (24,76.90,0.0430,59),(30,214.94,0.0376,40),(36,599.70,0.0385,24),
     (39,914.57,0.0536,14),(42,1563.40,0.1122,10),(45,2665.00,0.0303,8),(48,4735.33,0.0250,6)]
rows=[]
for n,ex,rm1,G in dat:
    k,lnEX,Bk=solve(4,n); cm=float(wexp(lnEX))
    Q=ex/cm; se=math.sqrt(rm1)/math.sqrt(G)
    rows.append((n,Q,math.log(Q),se))
    print('n=%2d Q=%.4f +-%.4f (%.1f%%)'%(n,Q,se,100*se))
def wfit(rows,cols):
    xs=[[c(r) for c in cols] for r in rows]; ys=[r[2] for r in rows]; w=[1.0/r[3]**2 for r in rows]
    p=len(cols); m=len(rows)
    A=[[sum(w[i]*xs[i][a]*xs[i][b] for i in range(m)) for b in range(p)] for a in range(p)]
    bb=[sum(w[i]*xs[i][a]*ys[i] for i in range(m)) for a in range(p)]
    aug=[A[i][:]+[bb[i]] for i in range(p)]
    for c in range(p):
        q=max(range(c,p),key=lambda r:abs(aug[r][c])); aug[c],aug[q]=aug[q],aug[c]
        d=aug[c][c]
        for cc in range(p+1): aug[c][cc]/=d
        for r in range(p):
            if r!=c:
                f=aug[r][c]
                for cc in range(p+1): aug[r][cc]-=f*aug[c][cc]
    sol=[aug[i][p] for i in range(p)]
    # inverse for errors
    M=[A[i][:]+[1.0 if i==j else 0.0 for j in range(p)] for i in range(p)]
    for c in range(p):
        q=max(range(c,p),key=lambda r:abs(M[r][c])); M[c],M[q]=M[q],M[c]
        d=M[c][c]
        for cc in range(2*p): M[c][cc]/=d
        for r in range(p):
            if r!=c:
                f=M[r][c]
                for cc in range(2*p): M[r][cc]-=f*M[c][cc]
    Ai=[row[p:] for row in M]
    se=[math.sqrt(Ai[i][i]) for i in range(p)]
    chi2=sum(w[i]*(ys[i]-sum(sol[a]*xs[i][a] for a in range(p)))**2 for i in range(m))
    return sol,se,chi2,m-p
for name,cols in (('a+delta n+gamma ln n',(lambda r:1.0, lambda r:r[0], lambda r:math.log(r[0]))),
                  ('a+delta n',(lambda r:1.0, lambda r:r[0])),
                  ('a+gamma ln n',(lambda r:1.0, lambda r:math.log(r[0]))),
                  ('a+delta n (n<=36)',(lambda r:1.0, lambda r:r[0]))):
    sub=rows if 'n<=36' not in name else [r for r in rows if r[0]<=36]
    sol,se,chi2,dof=wfit(sub,cols)
    print('%s : '%name+' '.join('%.5f+-%.5f'%(s,e) for s,e in zip(sol,se))+'  chi2=%.1f/%d'%(chi2,dof))
    if 'delta' in name:
        print('    delta/sigma = %.2f ; implied rate_simple-c4 = %s'%(sol[1]/se[1], '%.5f'%sol[1]))

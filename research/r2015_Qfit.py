# -*- coding: utf-8 -*-
import sys, math
sys.path.insert(0,'research')
from r2008_set import solve
G={12:293,15:299,18:199,21:99,24:59,30:40,36:24,48:6}
EXs={12:9.93,15:16.70,18:27.64,21:46.19,24:76.90,30:214.94,36:599.70,48:4735.33}
rows=[]
for n in sorted(EXs):
    k,lnEX,Bk=solve(4,n); ex=float(__import__('mpmath').exp(lnEX))
    Q=EXs[n]/ex
    sdrel=1.0/math.sqrt(G[n])
    rows.append((n,ex,EXs[n],Q,math.log(Q),sdrel))
    print('n=%2d EXcm=%12.4f EXsim=%10.2f Q=%.4f lnQ=%+.4f relerr=%.3f'%(n,ex,EXs[n],Q,math.log(Q),sdrel))
# fit lnQ = a + delta*n + gamma*ln n  (weighted by sdrel)
import itertools
xs=[[1.0,r[0],math.log(r[0])] for r in rows]; ys=[r[4] for r in rows]; w=[1.0/r[5]**2 for r in rows]
p=3; m=len(rows)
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
print('fit lnQ = a + delta*n + gamma*ln n : a=%.4f delta=%+.5f gamma=%+.4f'%(sol[0],sol[1],sol[2]))
# errors from inverse
def inv(M):
    n=len(M); M=[row[:]+[1.0 if i==j else 0.0 for j in range(n)] for i,row in enumerate(M)]
    for c in range(n):
        q=max(range(c,n),key=lambda r:abs(M[r][c])); M[c],M[q]=M[q],M[c]
        d=M[c][c]
        for cc in range(2*n): M[c][cc]/=d
        for r in range(n):
            if r!=c:
                f=M[r][c]
                for cc in range(2*n): M[r][cc]-=f*M[c][cc]
    return [row[n:] for row in M]
Ai=inv(A)
se=[math.sqrt(Ai[i][i]) for i in range(p)]
print('errors: a+-%.3f delta+-%.5f gamma+-%.4f'%(se[0],se[1],se[2]))
# alternative: fixed gamma=0.25 (theoretical log exponent difference)
print('')
print('--- fixed gamma=0.25, fit a+delta*n ---')
xs=[[1.0,r[0]] for r in rows]; ys=[r[4]-0.25*math.log(r[0]) for r in rows]
A2=[[sum(w[i]*xs[i][a]*xs[i][b] for i in range(m)) for b in range(2)] for a in range(2)]
b2=[sum(w[i]*xs[i][a]*ys[i] for i in range(m)) for a in range(2)]
det=A2[0][0]*A2[1][1]-A2[0][1]*A2[1][0]
a=(b2[0]*A2[1][1]-A2[0][1]*b2[1])/det; d=(A2[0][0]*b2[1]-b2[0]*A2[1][0])/det
print('a=%.4f delta=%+.5f'%(a,d))
print('--- fixed gamma=0 ---')
ys=[r[4] for r in rows]
b2=[sum(w[i]*xs[i][a]*ys[i] for i in range(m)) for a in range(2)]
det=A2[0][0]*A2[1][1]-A2[0][1]*A2[1][0]
a2=(b2[0]*A2[1][1]-A2[0][1]*b2[1])/det; d2=(A2[0][0]*b2[1]-b2[0]*A2[1][0])/det
print('a=%.4f delta=%+.5f'%(a2,d2))

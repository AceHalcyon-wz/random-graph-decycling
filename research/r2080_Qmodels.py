# research/r2080_Qmodels.py : model comparison for ln Q with the theoretically-motivated correction basis
import math, itertools
dat=[(12,1.9256,0.0625,293),(15,2.0174,0.0565,299),(18,2.0624,0.0509,199),(21,2.1162,0.0438,99),
     (24,2.1536,0.0430,59),(30,2.2273,0.0376,40),(36,2.2785,0.0385,24),
     (39,2.0987,0.0536,14),(42,2.1639,0.1122,10),(45,2.2222,0.0303,8),(48,2.3763,0.0250,6)]
def wls(rows,feat,names):
    n=len(rows)
    A=[[f(nn) for f in feat] for nn,Q,rm1,G in rows]
    y=[math.log(Q) for nn,Q,rm1,G in rows]
    w=[G/rm1 for nn,Q,rm1,G in rows]   # 1/sd^2 with sd=sqrt(rm1/G) (R1690 convention)
    m=len(feat)
    # normal equations
    M=[[sum(w[i]*A[i][a]*A[i][b] for i in range(n)) for b in range(m)] for a in range(m)]
    v=[sum(w[i]*A[i][a]*y[i] for i in range(n)) for a in range(m)]
    # gauss
    import copy
    MM=copy.deepcopy(M); vv=v[:]
    for c in range(m):
        p=max(range(c,m),key=lambda r:abs(MM[r][c])); MM[c],MM[p]=MM[p],MM[c]; vv[c],vv[p]=vv[p],vv[c]
        for rr in range(c+1,m):
            f=MM[rr][c]/MM[c][c]
            for cc in range(c,m): MM[rr][cc]-=f*MM[c][cc]
            vv[rr]-=f*vv[c]
    sol=[0]*m
    for c in range(m-1,-1,-1):
        s=vv[c]-sum(MM[c][cc]*sol[cc] for cc in range(c+1,m))
        sol[c]=s/MM[c][c]
    c2=sum(w[i]*(y[i]-sum(sol[a]*A[i][a] for a in range(m)))**2 for i in range(n))
    return sol,c2,n-m
sets={'8 pts (n<=36 + 48)':[r for r in dat if r[0]<=36 or r[0]==48],
      '11 pts':dat,
      '7 pts (n<=36)':[r for r in dat if r[0]<=36]}
models={
 'a + b n^-1/2':[lambda n:1.0, lambda n:n**-0.5],
 'a + b n^-1/2 + c n^-1':[lambda n:1.0, lambda n:n**-0.5, lambda n:1.0/n],
 'a + b n^-1':[lambda n:1.0, lambda n:1.0/n],
 'a + b n^-1/2 + c n^-1 + d n^-3/2':[lambda n:1.0, lambda n:n**-0.5, lambda n:1.0/n, lambda n:n**-1.5],
 'a + b ln n/n':[lambda n:1.0, lambda n:math.log(n)/n],
}
for label,rows in sets.items():
    print('===',label)
    for name,feat in models.items():
        sol,c2,dof=wls(rows,feat,name)
        print('  %-34s coef=%s chi2=%.2f/%d  Qinf=%.4f'%(name,
            ' '.join('%.4f'%s for s in sol), c2, dof, math.exp(sol[0])))
    # explicit delta model (R1690 form, alpha=1/4) for comparison
    sol,c2,dof=wls(rows,[lambda n:1.0, lambda n:-n, lambda n:0.25*math.log(n)],'d')
    print('  %-34s coef=%s chi2=%.2f/%d'%('a - delta n + 0.25 ln n',' '.join('%.4f'%s for s in sol),c2,dof))

# -*- coding: utf-8 -*-
import math, json
ser={4:[(12,9.93),(15,16.70),(18,27.64),(21,46.19),(24,76.90),(30,214.94),(36,599.70)],
     3:[(12,60.05),(16,232.32),(20,898.62),(24,3511.83)]}
def fit(rows,p):
    xs=[[r[0],-math.log(r[0]),1.0][:p] for r in rows]; ys=[math.log(r[1]) for r in rows]
    m=len(rows)
    A=[[sum(xs[i][a]*xs[i][b] for i in range(m)) for b in range(p)] for a in range(p)]
    bb=[sum(xs[i][a]*ys[i] for i in range(m)) for a in range(p)]
    M=[row[:]+[bb[i]] for i,row in enumerate(A)]
    for c in range(p):
        q=max(range(c,p),key=lambda r:abs(M[r][c])); M[c],M[q]=M[q],M[c]
        for r in range(p):
            if r!=c:
                f=M[r][c]/M[c][c]
                for cc in range(c,p+1): M[r][cc]-=f*M[c][cc]
    sol=[M[i][p]/M[i][i] for i in range(p)]
    res=[ys[i]-sum(sol[a]*xs[i][a] for a in range(p)) for i in range(m)]
    return sol,(sum(x*x for x in res)/m)**0.5
for d in (4,3):
    rows=ser[d]
    for p in (2,3):
        sol,rms=fit(rows,p)
        print('d=%d p=%d  ' %(d,p)+'  '.join('%.5f'%s for s in sol)+'  rms=%.5f'%rms)
    # fixed h = c_d
    cd={4:0.17441,3:0.34657}[d]
    # lnEX - cd n = -alpha ln n + c
    xs=[[-math.log(r[0]),1.0] for r in rows]; ys=[math.log(r[1])-cd*r[0] for r in rows]
    m=len(rows); A=[[sum(xs[i][a]*xs[i][b] for i in range(m)) for b in range(2)] for a in range(2)]
    bb=[sum(xs[i][a]*ys[i] for i in range(m)) for a in range(2)]
    det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    al=(bb[0]*A[1][1]-A[0][1]*bb[1])/det; c=(A[0][0]*bb[1]-bb[0]*A[1][0])/det
    res=[ys[i]-(al*xs[i][0]+c) for i in range(m)]
    print('   fixed h=%.5f -> alpha=%.4f c=%.3f rms=%.5f'%(cd,al,c,(sum(x*x for x in res)/m)**0.5))

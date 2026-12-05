# -*- coding: utf-8 -*-
import math
def fit3(rows):
    xs=[[r[0],-math.log(r[0]),1.0] for r in rows]; ys=[math.log(r[1]) for r in rows]
    m=len(rows); p=3
    A=[[sum(xs[i][a]*xs[i][b] for i in range(m)) for b in range(p)] for a in range(p)]
    bb=[sum(xs[i][a]*ys[i] for i in range(m)) for a in range(p)]
    # inverse
    def inv(M):
        n=len(M); aug=[row[:]+[1.0 if i==j else 0.0 for j in range(n)] for i,row in enumerate(M)]
        for c in range(n):
            q=max(range(c,n),key=lambda r:abs(aug[r][c])); aug[c],aug[q]=aug[q],aug[c]
            d=aug[c][c]
            for cc in range(2*n): aug[c][cc]/=d
            for r in range(n):
                if r!=c:
                    f=aug[r][c]
                    for cc in range(2*n): aug[r][cc]-=f*aug[c][cc]
        return [row[n:] for row in aug]
    Ai=inv(A)
    sol=[sum(Ai[a][b]*bb[b] for b in range(p)) for a in range(p)]
    res=[ys[i]-sum(sol[a]*xs[i][a] for a in range(p)) for i in range(m)]
    s2=sum(r*r for r in res)/(m-p)
    se=[math.sqrt(s2*Ai[a][a]) for a in range(p)]
    corr=[[Ai[a][b]/math.sqrt(Ai[a][a]*Ai[b][b]) for b in range(p)] for a in range(p)]
    return sol,se,corr,(sum(r*r for r in res)/m)**0.5
ser={4:[(12,9.93),(15,16.70),(18,27.64),(21,46.19),(24,76.90),(30,214.94),(36,599.70)],
     3:[(12,60.05),(16,232.32),(20,898.62),(24,3511.83)]}
for d in (4,3):
    sol,se,corr,rms=fit3(ser[d])
    print('d=%d h=%.5f+-%.5f  alpha=%.4f+-%.4f  C=%.3f  rms=%.5f'%(d,sol[0],se[0],-sol[1],se[1],sol[2],rms))
    print('   corr(h,alpha)=%.3f  corr(h,C)=%.3f  corr(alpha,C)=%.3f'%(corr[0][1],corr[0][2],corr[1][2]))
    print('   h-c4 = %.5f  (=%.1f sigma)'%(sol[0]-{4:0.174416,3:0.346574}[d],(sol[0]-{4:0.174416,3:0.346574}[d])/se[0]))

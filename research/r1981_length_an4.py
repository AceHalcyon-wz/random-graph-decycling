# -*- coding: utf-8 -*-
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1977_length.json'))
BINS=[[3,3],[4,4],[5,5],[6,6],[7,7],[8,8],[9,9],[10,10],[11,12],[13,16],[17,99]]
NB=len(BINS)
def fit(xs,ys):
    m=len(xs); mx=sum(xs)/m; my=sum(ys)/m
    sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    p=sxy/sxx; q=my-p*mx; rms=(sum((y-(p*x+q))**2 for x,y in zip(xs,ys))/m)**0.5
    return p,q,rms
for d in (4,3):
    S=[r for r in rows if r['d']==d]
    A=[sum(r['S2b'])/r['EX1']**2 for r in S]
    p,q,rms=fit([math.log(r['n']) for r in S],[math.log(v) for v in A])
    print('d=%d: A ∝ n^%.3f  (rms %.3f)'%(d,p,rms))
    # W and Cov summaries
    W=[];CC=[]
    for r in S:
        E2=r['EX1']**2
        W.append(sum(r['Y2'][b]-r['Y'][b]**2-r['S2b'][b] for b in range(NB))/E2)
        CC.append(sum(r['YY'][b][c]-r['Y'][b]*r['Y'][c] for b in range(NB) for c in range(NB) if b!=c)/E2)
    def st(v):
        m=len(v); mu=sum(v)/m; sd=(sum((x-mu)**2 for x in v)/(m-1))**0.5
        return mu,sd,sd/m**0.5
    print('  W all: mean=%.4f sd=%.4f sem=%.4f'%st(W))
    print('  Cov all: mean=%.4f sd=%.4f sem=%.4f'%st(CC))
    if d==4:
        idx=[i for i,r in enumerate(S) if r['n']>=18]
        print('  Cov n>=18: mean=%.4f sd=%.4f sem=%.4f (m=%d)'%(*st([CC[i] for i in idx]),len(idx)))
        idx2=[i for i,r in enumerate(S) if 18<=r['n']<=45]
        print('  Cov 18<=n<=45: mean=%.4f sem=%.4f'%(st([CC[i] for i in idx2])[0],st([CC[i] for i in idx2])[2]))
        # crossing between 15 and 18
        c15=CC[S.index([r for r in S if r['n']==15][0])]; c18=CC[S.index([r for r in S if r['n']==18][0])]
        print('  Cov crossing n=%.1f'%(15+3*c15/(c15-c18)))
    print('  Cov per n:',['%.4f'%v for v in CC])
    print('  W per n:',['%+.4f'%v for v in W])
print('DONE')

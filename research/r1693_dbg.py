import json, numpy as np
NINE=['T3','C4','C5','N5','N6','BOW','C6','P6','TR6']
for path in ['logs/r1689_d3_n16.json','logs/r1689_d4_n15.json','logs/r1689_d4_n18.json']:
    d=json.load(open(path)); rows=d['rows']; G=len(rows)
    C=np.array([[r[c] for c in NINE] for r in rows],float)
    F=np.array([r['F'] for r in rows],float)
    sd=C.std(axis=0); sd[sd==0]=1
    X=np.column_stack([np.ones(G)]+[((C[:,i]-C[:,i].mean())/sd[i]) for i in range(9)])
    print('===',path,'G=',G,'rankX=',np.linalg.matrix_rank(X),'cond=%.2e'%np.linalg.cond(X))
    for j in range(2,8):
        y=F[:,j]; beta,*_=np.linalg.lstsq(X,y,rcond=None); res=y-X@beta
        r2=1-res.var()/y.var()
        print('  j=%d  max|res|/max|y|=%.2e  R2=%.10f  std(y)=%.4g'%(j+1,np.abs(res).max()/np.abs(y).max(),r2,y.std()))
    # column spreads within coords
    print('  coord spreads:',['%.3g'%x for x in C.std(axis=0)])

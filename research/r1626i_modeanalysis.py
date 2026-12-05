
# r1626i_modeanalysis.py : what graph statistic explains the pf-count fluctuation?
import json,sys,glob,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
for path in sorted(glob.glob('logs/r1626g_n*.json')):
    d=json.load(open(path))
    rows=d['rows']
    if len(rows)<50: continue
    n=d['n']; G=len(rows)
    R=lambda key: np.array([r[key] for r in rows],float)
    Xpf=R('X_pf'); Xraw=R('X_raw'); Xc1=R('X_c1')
    good=Xpf>0
    lx=np.log(np.maximum(Xpf,1e-9))
    mu=lx[good].mean(); sd=lx[good].std(ddof=1)
    print('==== n=%d G=%d  mean X_pf=%.1f  sd(log X_pf)=%.4f (rel sd %.3f)  Cpf=%.3f'%(
        n,G,Xpf.mean(),sd,Xpf.std(ddof=1)/Xpf.mean(),(Xpf.var(ddof=0)/Xpf.mean()**2-0)*math.sqrt(n)))
    cands=['T3','T4','T5','mu_e','sd_e']
    print('   stat        mean     sd      corr(logXpf)  corr(logXraw)  R2')
    for c in cands:
        z=R(c)
        # Pearson corr on good subset
        c1=np.corrcoef(z[good],lx[good])[0,1]
        c2=np.corrcoef(z[good],np.log(np.maximum(Xraw,1))[good])[0,1]
        print('   %-8s %8.3f %7.3f   %+8.3f     %+8.3f'%(c,z.mean(),z.std(ddof=1),c1,c2))
    # regression on all stats
    X=np.column_stack([R(c)[good] for c in cands]); y=lx[good]
    X1=np.column_stack([np.ones(len(y)),X])
    beta,res,rank,sv=np.linalg.lstsq(X1,y,rcond=None)
    yh=X1@beta; ss=((y-yh)**2).sum(); sst=((y-y.mean())**2).sum()
    print('   joint R2=%.3f   coefs: const %+0.4f | '%(1-ss/sst,beta[0])+' '.join('%s %+0.4f'%(c,b) for c,b in zip(cands,beta[1:])))
    # vs X_raw: how much of pf variance is "the raw mode"?
    print('   corr(Xpf,Xraw)=%+.3f  corr(Xc1,Xraw)=%+.3f  Var(Xpf)/Var(Xraw)=%.3f'%(
        np.corrcoef(Xpf,Xraw)[0,1],np.corrcoef(Xc1,Xraw)[0,1],Xpf.var()/Xraw.var()))
    # Variance decomposition: Var(log Xpf) under the fitted model

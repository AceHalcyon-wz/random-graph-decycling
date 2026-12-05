
import json,sys,glob,numpy as np
sys.stdout.reconfigure(encoding='utf-8')
files=sorted(glob.glob('logs/r1624a_far*.json'))
pool={}
for p in files:
    try: dat=json.load(open(p))
    except Exception as e: print('SKIP',p,e); continue
    if not isinstance(dat,list): dat=[dat]
    for rec in dat:
        if not isinstance(rec,dict): continue
        if rec.get('d',4)!=4: continue
        n=rec['n']; pg=rec.get('pg')
        if not pg: continue
        N=np.array(pg['N'],float); cnt=np.array(pg['cnt'],float)
        if cnt.ndim!=2: continue
        an=cnt[:,2]; pf=N-an
        pool.setdefault(n,[[],[]])
        pool[n][0].append(N); pool[n][1].append(pf)
rows=[]; print('n     G     EX_raw    EX_pf    v_r     v_p     Phi      SE(Phi)  v_log   exc_pf  ratio  minXpf  zeros')
for n in sorted(pool):
    N=np.concatenate(pool[n][0]); pf=np.concatenate(pool[n][1])
    G=len(N); m=np.mean(N)
    ok=(N>0)&(pf>0)
    lr=np.log(N[ok]); lp=np.log(pf[ok]/N[ok]); lf=np.log(pf[ok])
    v_r=np.var(lr,ddof=1); v_p=np.var(lp,ddof=1); v_log=np.var(lf,ddof=1)
    sr,sp=np.sqrt(v_r),np.sqrt(v_p); Phi=(sr-sp)**2
    se_vr=v_r*np.sqrt(2/G); se_vp=v_p*np.sqrt(2/G)
    se_sr=se_vr/(2*sr); se_sp=se_vp/(2*sp)
    se_phi=2*abs(sr-sp)*np.hypot(se_sr,se_sp)
    exc_pf=np.var(pf,ddof=1)/np.mean(pf)**2
    ratio=exc_pf/v_log
    rows.append(dict(n=n,G=int(G),EX_raw=float(np.mean(N)),EX_pf=float(np.mean(pf)),v_r=float(v_r),v_p=float(v_p),
                     Phi=float(Phi),se_Phi=float(se_phi),v_log=float(v_log),exc_pf=float(exc_pf),ratio=float(ratio),
                     min_pf=int(pf.min()),zeros=int((pf<=0).sum()),
                     c=float(np.mean(lf)/n),
                     q01=float(np.quantile(lf,0.01)),q05=float(np.quantile(lf,0.05)),q25=float(np.quantile(lf,0.25)),
                     med=float(np.median(lf)),mean_lf=float(np.mean(lf)),sd_lf=float(np.std(lf,ddof=1))))
    print('%2d %6d %9.2f %9.2f %7.4f %7.4f %8.5f %8.5f %7.4f %8.5f %6.3f %6d %5d'%(
        n,G,np.mean(N),np.mean(pf),v_r,v_p,Phi,se_phi,v_log,exc_pf,ratio,pf.min(),(pf<=0).sum()))
# weighted mean of Phi for n>=27
sub=[r for r in rows if r['n']>=27]
w=np.array([1/r['se_Phi']**2 for r in sub]); y=np.array([r['Phi'] for r in sub])
mu=np.sum(w*y)/np.sum(w); se=np.sqrt(1/np.sum(w)); chi2=np.sum(w*(y-mu)**2)
print('\nPhi weighted mean (n>=27, %d pts) = %.5f +- %.5f  chi2=%.2f/%d'%(len(sub),mu,se,chi2,len(sub)-1))
sub18=[r for r in rows if r['n']>=18]
w2=np.array([1/r['se_Phi']**2 for r in sub18]); y2=np.array([r['Phi'] for r in sub18])
print('Phi weighted mean (n>=18, %d pts) = %.5f +- %.5f chi2=%.2f/%d'%(len(sub18),np.sum(w2*y2)/np.sum(w2),np.sqrt(1/np.sum(w2)),np.sum(w2*(y2-np.sum(w2*y2)/np.sum(w2))**2),len(sub18)-1))
print('ratio(exc/v_log): mean %.3f min %.3f max %.3f'%(np.mean([r['ratio'] for r in rows]),min(r['ratio'] for r in rows),max(r['ratio'] for r in rows)))
print('v_log: max %.4f  (n=%d)  first %.4f last %.4f'%(max(r['v_log'] for r in rows),max(rows,key=lambda r:r['v_log'])['n'],rows[0]['v_log'],rows[-1]['v_log']))
print('c=mean(log X_pf)/n: %.4f .. %.4f'%(rows[0]['c'],rows[-1]['c']))
# Chebyshev implied bound for P[X=0]: P[log X <= cn - t] <= v_log/t^2 with t=cn/2
for r in rows:
    t=r['c']*r['n']/2
    r['Chb']=r['v_log']/(t*t)
print('\nChebyshev bound P[X_pf=0] <= v_log/(c n/2)^2:')
print(', '.join('n=%d:%.4f'%(r['n'],r['Chb']) for r in rows))
print('zeros total', sum(r['zeros'] for r in rows), 'min X_pf over all', min(r['min_pf'] for r in rows), 'total graphs', sum(r['G'] for r in rows))
# log-tail quantiles in sigma units
print('\nquantiles of log X_pf in sigma units (mean=0):')
for r in rows:
    sd=r['sd_lf']; mu2=r['mean_lf']
    print('n=%2d  G=%5d  sd=%.4f  1%%=%+.2fsig  5%%=%+.2fsig  25%%=%+.2fsig  med=%+.2fsig'%(
        r['n'],r['G'],sd,(r['q01']-mu2)/sd,(r['q05']-mu2)/sd,(r['q25']-mu2)/sd,(r['med']-mu2)/sd))
json.dump(rows,open('logs/r1705_far_floor.json','w'),indent=1)
print('\nwrote logs/r1705_far_floor.json')

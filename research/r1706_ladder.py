
import json,numpy as np,sys
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1705_far_floor.json'))
sub=[r for r in rows if r['n']>=27]
w=np.array([1/r['se_Phi']**2 for r in sub]); y=np.array([r['Phi'] for r in sub])
Phi=float(np.sum(w*y)/np.sum(w)); se=float(np.sqrt(1/np.sum(w)))
ratio=float(np.mean([r['ratio'] for r in rows])); rmin=float(min(r['ratio'] for r in rows))
vr=float(np.mean([r['v_r'] for r in rows if r['n']>=27])); vp=float(np.mean([r['v_p'] for r in rows if r['n']>=27]))
c=float(np.mean([r['c'] for r in rows if r['n']>=27]))
print('Phi=%.5f+-%.5f  ratio=%.3f (min %.3f) vr=%.4f vp=%.4f c=%.4f'%(Phi,se,ratio,rmin,vr,vp,c))
cross=2*np.sqrt(vr*vp)
floor_exc=ratio*Phi
print('cross=%.4f floor_exc=%.5f  cap=%.4f'%(cross,floor_exc,1/(1+floor_exc)))
# kappa(n) from kappa proportional to n^-1.45 anchored at n=51 kappa=0.1105
k51=0.1105; p=1.45
print('\n n   kappa   coh_term  exc_pred  P_cap')
for n in [54,60,80,100,150,200,300,500,1000]:
    k=k51*(n/51.0)**(-p)
    exc=floor_exc+ratio*cross*k
    print('%4d %7.4f %8.5f %8.5f %7.4f'%(n,k,cross*k,exc,1/(1+exc)))
# measured exc vs this two-term formula at the far points (kappa measured? use corr-based kappa)
print('\ncheck two-term formula on far points (kappa from corr):')
for r in rows:
    if r['n']<18: continue
    card=np.sqrt(r['v_r']*r['v_p'])
    kappa=(r['v_log']-r['Phi'])/(2*card) if card>0 else float('nan')
    exc=floor_exc+ratio*2*card*kappa
    print('n=%2d Phi=%.4f vlog=%.4f kappa=%.3f exc=%.4f pred=%.4f'%(r['n'],r['Phi'],r['v_log'],kappa,r['exc_pf'],exc))
# universal Chebyshev bound with worst constants
vmax=max(r['v_log'] for r in rows); cmin=min(r['c'] for r in rows)
print('\nvmax=%.4f cmin=%.4f -> bound 4v/(c^2 n^2) = %.3f/n^2'%(vmax,cmin,4*vmax/(cmin**2)))
print('bound at n=12/51: %.4f %.4f'%(4*vmax/(cmin**2*144),4*vmax/(cmin**2*51**2)))
print('asymptotic bound with v=Phi: %.3f/n^2'%(4*Phi/(cmin**2)))

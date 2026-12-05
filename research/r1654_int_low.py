"""r1654_int_low.py : low-n within-trajectory (interventional) T3 responses.
usage: r1654_int_low.py outjson
Reads logs/r1653_d{d}_n{n}s*.json trajectories, groups by (file,gi), computes
  (a) three-predictor diff OLS: dlogX = b0 + b3 dT3 + b4 dT4 + bl dalamn ;
  (b) single-predictor totals: dlogX = c0 + c3 dT3 ;
  (c) step-0 cross-section single-predictor.
for log X_pf, log X_raw, log p (p = X_pf/X_raw).
"""
import glob, json, sys
import numpy as np, os
sys.stdout.reconfigure(encoding='utf-8')

SEGS = [(4,12),(4,15),(4,18),(3,12),(3,16)]

def load(g):
    traj = {}
    for p in sorted(glob.glob(g)):
        tag = os.path.basename(p)
        d = json.load(open(p))
        for r in d['rows']:
            k = (tag, r['gi'])
            traj.setdefault(k, []).append(r)
    out = []
    for k, v in traj.items():
        v.sort(key=lambda r: r['st'])
        out.append(v)
    return out

def ols(X, y):
    X = np.column_stack([np.ones(len(y))] + list(X))
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    ss = float(np.sum((y - y.mean())**2))
    r2 = 1 - float(np.sum(resid**2)) / ss if ss > 0 else 1.0
    return beta, r2

def main():
    out = {}
    for (d,n) in SEGS:
        g = 'logs/r1653_d%d_n%ds*.json' % (d,n)
        trajs = load(g)
        if not trajs:
            print('MISSING', g); continue
        res = {}
        for layer in ('pf','raw','p'):
            b3s=[]; b4s=[]; bls=[]; r2s=[]
            c3s=[]; c3s_se=[]
            for v in trajs:
                T3=np.array([r['T3'] for r in v],float)
                T4=np.array([r['T4'] for r in v],float)
                lam=np.array([r['lamn'] for r in v],float)
                Xr=np.array([r['Xr'] for r in v],float)
                Xp=np.array([r['Xpf'] for r in v],float)
            # guard: zero counts
                if np.any(Xr<=0): Xr=np.maximum(Xr,0.5)
                if np.any(Xp<=0): Xp=np.maximum(Xp,0.5)
                if layer=='pf': y=np.log(Xp)
                elif layer=='raw': y=np.log(Xr)
                else: y=np.log(Xp)-np.log(Xr)
                dy=np.diff(y); dT3=np.diff(T3); dT4=np.diff(T4); dl=np.diff(lam)
                beta,r2=ols([dT3,dT4,dl],dy)
                b3s.append(beta[1]); b4s.append(beta[2]); bls.append(beta[3]); r2s.append(r2)
                beta2,_=ols([dT3],dy)
                c3s.append(beta2[1])
            b3s=np.array(b3s); c3s=np.array(c3s)
            res[layer]=dict(b3=float(b3s.mean()), b3_se=float(b3s.std(ddof=1)/np.sqrt(len(b3s))),
                            b4=float(np.mean(b4s)), bl=float(np.mean(bls)), r2=float(np.mean(r2s)),
                            tot=float(c3s.mean()), tot_se=float(c3s.std(ddof=1)/np.sqrt(len(c3s))))
        # step-0 cross-section single predictor
        Xp0=np.array([v[0]['Xpf'] for v in trajs],float); Xr0=np.array([v[0]['Xr'] for v in trajs],float)
        T30=np.array([v[0]['T3'] for v in trajs],float)
        Xp0=np.maximum(Xp0,0.5); Xr0=np.maximum(Xr0,0.5)
        xres={}
        for layer,y in (('pf',np.log(Xp0)),('raw',np.log(Xr0)),('p',np.log(Xp0)-np.log(Xr0))):
            beta,r2=ols([T30],y); xres[layer]=dict(b3=float(beta[1]), r2=float(r2))
        out['%d_%d'%(d,n)]=dict(G=len(trajs), steps=len(trajs[0]), within=res, cross=xres)
        print('d=%d n=%d G=%d steps=%d'%(d,n,len(trajs),len(trajs[0])))
        for layer in ('pf','raw','p'):
            r=res[layer]
            print('  %-4s b3=%+0.4f+-%0.4f b4=%+0.4f bl=%+0.4f R2=%.3f | tot3=%+0.4f+-%0.4f | cross=%+0.4f (R2 %.3f)'%(
                layer, r['b3'], r['b3_se'], r['b4'], r['bl'], r['r2'], r['tot'], r['tot_se'],
                xres[layer]['b3'], xres[layer]['r2']))
    json.dump(out, open(sys.argv[1],'w'))
    print('WROTE', sys.argv[1])

if __name__=="__main__":
    main()

# r1628h_kappa.py : coherence deficit + channel growth exponents (d4 & d3, far series)
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
def series(dtarget):
    R={}
    for p in sorted(glob.glob('logs/r1624a_far*.json')):
        if dtarget==4 and 'd3' in p: continue
        try: obj=json.load(open(p))
        except Exception: continue
        items = obj if isinstance(obj,list) else [obj]
        for r in items:
            if not isinstance(r,dict) or 'pg' not in r: continue
            d=r.get('d') or (3 if 'd3' in p else 4)
            if d!=dtarget: continue
            N=np.array(r['pg']['N'],float); cnt=np.array(r['pg']['cnt'],float)
            if cnt.ndim!=2: continue
            xp=cnt[:,0]+cnt[:,1]
            if (xp<=0).any(): continue
            R.setdefault(r['n'],[[],[]]); R[n] if False else None
            R[r['n']][0].append(N); R[r['n']][1].append(xp)
    return R
def analyse(R):
    out=[]
    for n in sorted(R):
        xr=np.concatenate(R[n][0]); xp=np.concatenate(R[n][1])
        if len(xr)<30: continue
        lraw=np.log(xr); lp=np.log(xp/xr); lpf=np.log(xp)
        vr=float(lraw.var(ddof=1)); vp=float(lp.var(ddof=1)); v=float(lpf.var(ddof=1))
        cov=float(np.cov(lraw,lp)[0,1]); corr=float(np.corrcoef(lraw,lp)[0,1])
        base=(math.sqrt(vr)-math.sqrt(vp))**2
        kap=(v-base)/(2*math.sqrt(vr*vp))
        out.append(dict(n=n,G=int(len(xr)),vr=vr,vp=vp,v=v,corr=corr,base=base,kappa=kap,
                        exc=float(xp.var(ddof=1))/float(xp.mean()**2),EXraw=float(xr.mean()),EXpf=float(xp.mean())))
    return out
def wls(x,y,sy):
    w=1.0/np.asarray(sy)**2; A=np.column_stack([np.ones(len(x)),x])
    W=np.diag(w); b=np.linalg.solve(A.T@W@A,A.T@W@y)
    r=y-A@b; chi=float((w*r*r).sum()); dof=len(x)-2
    cov=np.linalg.pinv(A.T@W@A); return b,np.sqrt(np.diag(cov)),chi,dof
for d in (4,3):
    R=series(d)
    if not R: continue
    rows=analyse(R)
    print('=== d=%d  '%d, 'n=',' '.join(str(r['n']) for r in rows))
    print('  vr    :',' '.join('%.4f'%r['vr'] for r in rows))
    print('  vp    :',' '.join('%.4f'%r['vp'] for r in rows))
    print('  v     :',' '.join('%.4f'%r['v'] for r in rows))
    print('  corr  :',' '.join('%+.3f'%r['corr'] for r in rows))
    print('  base  :',' '.join('%.4f'%r['base'] for r in rows))
    print('  kappa :',' '.join('%.4f'%r['kappa'] for r in rows))
    print('  exc   :',' '.join('%.5f'%r['exc'] for r in rows))
    if d==4:
        sub=[r for r in rows if r['n']>=24]
        x=np.log([r['n'] for r in sub])
        for key in ('vr','vp','kappa','base','v'):
            b,se,chi,dof=wls(x,np.log([r[key] for r in sub]),[0.05]*len(sub))
            print('  fit %-5s ~ n^%+.3f +- %.3f  (chi2=%.1f/%d)'%(key,b[1],se[1],chi,dof))
        # kappa*sqrt(n)
        print('  kappa*sqrt(n):',' '.join('%.3f'%(r['kappa']*math.sqrt(r['n'])) for r in rows if r['n']>=21))
    json.dump(rows,open('logs/r1628h_kappa_d%d.json'%d,'w'),indent=1)

# r1628g_far_split.py : two-channel decomposition on the FULL far series (n=12..51)
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
R={}
for p in sorted(glob.glob('logs/r1624a_far*.json')):
    if 'd3' in p: continue
    try: obj=json.load(open(p))
    except Exception: continue
    items = obj if isinstance(obj,list) else [obj]
    for r in items:
        if not isinstance(r,dict) or 'pg' not in r: continue
        if (r.get('d') or 4)!=4: continue
        n=r['n']; N=np.array(r['pg']['N'],float); cnt=np.array(r['pg']['cnt'],float)
        if cnt.ndim!=2: continue
        xp=cnt[:,0]+cnt[:,1]
        R.setdefault(n,[[],[]]); R[n][0].append(N); R[n][1].append(xp)
out=[]
print('%-3s %5s %10s %10s %8s %8s %8s %8s %7s %6s %6s %6s %8s %9s'%('n','G','EX_raw','EX_pf','exc','vr','vp','2cov','corr','sh_r','sh_p','sh_c','sqtvp','closure'))
for n in sorted(R):
    xr=np.concatenate(R[n][0]); xp=np.concatenate(R[n][1])
    if len(xr)<30: continue
    lraw=np.log(xr); lp=np.log(xp/xr); lpf=np.log(xp)
    vr=float(lraw.var(ddof=1)); vp=float(lp.var(ddof=1)); v=float(lpf.var(ddof=1))
    cov=float(np.cov(lraw,lp)[0,1]); corr=float(np.corrcoef(lraw,lp)[0,1])
    exc=float(xp.var(ddof=1))/float(xp.mean()**2)
    q=float(xp.mean()/xr.mean()); bino=float((1-q)/(q*xr.mean()))
    print('%-3d %5d %10.1f %10.1f %8.5f %8.5f %8.5f %8.5f %7.3f %6.2f %6.2f %6.2f %8.4f %9.1e'%(
        n,len(xr),xr.mean(),xp.mean(),exc,vr,vp,2*cov,corr,vr/v,vp/v,2*cov/v,math.sqrt(n*vp),abs(v-(vr+vp+2*cov))))
    out.append(dict(n=n,G=int(len(xr)),EXraw=float(xr.mean()),EXpf=float(xp.mean()),exc=exc,vlpf=v,vr=vr,vp=vp,
                    cov=cov,twocov=2*cov,corr=corr,sh_raw=vr/v,sh_p=vp/v,sh_cov=2*cov/v,sqtvp=math.sqrt(n*vp),
                    q=q,bino=bino,ovd=vp/bino))
json.dump(out,open('logs/r1628g_far_split.json','w'),indent=1)

import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
# (a) far-series Cpf from pg directly
far={}
for p in sorted(glob.glob('logs/r1624a_far*.json')):
    if 'd3' in p: continue
    try: runs=json.load(open(p))
    except Exception: continue
    for run in runs:
        if not isinstance(run,dict) or 'pg' not in run: continue
        n=int(run['n']); N=run['pg']['N']; cnt=run['pg']['cnt']
        if len(N)<10: continue
        Xp=[N[i]-(cnt[i][2] if len(cnt[i])>2 else 0) for i in range(len(N))]
        far.setdefault(n,[]).extend(Xp)
print('far series: n G mean_Xpf exc_pf Cpf')
farC={}
for n in sorted(far):
    X=np.array(far[n],float)
    if len(X)<20: continue
    exc=float(X.var(ddof=1)/X.mean()**2); C=exc*math.sqrt(n)
    farC[n]=[len(X),float(X.mean()),exc,C]
    print('  %2d %5d %10.1f %+.5f %.4f'%(n,len(X),X.mean(),exc,C))
json.dump({str(k):v for k,v in farC.items()},open('logs/r1631g_farCpf.json','w'))
# (b) hi-only fits with bootstrap SE
hi=json.load(open('logs/r1631f_geo_hi.json'))
def wls(xs,ys,es):
    x=np.array(xs);y=np.array(ys);w=1/np.array(es)**2
    A=np.column_stack([np.ones(len(x)),x])
    c=np.linalg.solve(A.T@(w[:,None]*A),A.T@(w*y)); cov=np.linalg.inv(A.T@(w[:,None]*A))
    chi2=float(np.sum(w*(y-A@c)**2)); return float(c[1]),float(math.sqrt(cov[1,1])),chi2,len(x)-2
print()
print('hi-only WLS fits (weights from bootstrap SE)')
pts=[]
for k,v in hi.items():
    d,n=[int(q) for q in k.split('_')]
    if d==4: pts.append((n,v))
pts.sort()
for nm,key in [('kappa','kappa'),('kmin','kmin'),('rhoE','rhoE'),('kL','kL'),('gap','gap'),('R2p','R2p'),('R2r','R2r')]:
    xs=[];ys=[];es=[]
    for n,v in pts:
        val=v[key] if key not in ('rhoE',) else 1+v['rhoE']
        se=v['se'][key]
        if val is None or not np.isfinite(val) or val<=0: continue
        rel=se/val if se and val>0 else 0.15
        xs.append(math.log(n)); ys.append(math.log(val)); es.append(min(max(rel,0.02),1.0))
    f=wls(xs,ys,es)
    print('  %-6s exponent %+0.3f +- %.3f  chi2 %.1f/%d (%d pts)'%(nm,f[0],f[1],f[2],f[3],len(xs)))
print()
print('hi-only table: n G kappa se DA DB rhoE R2r R2p kmin')
for n,v in pts:
    print('  %2d %5d %.4f %.4f %.4f %.4f %+.3f %.3f %.3f %.4f'%(n,v['G'],v['kappa'],v['se']['kappa'],1-abs(v['A']),abs(v['B']),v['rhoE'],v['R2r'],v['R2p'],v['kmin']))
json.dump([{'n':n,**{k:v[k] for k in ('G','kappa','kmin','corr','corrL','theta','rhoE','R2r','R2p','gap','A','B','a','b','se')}} for n,v in pts],
          open('logs/r1631g_hi_table.json','w'))

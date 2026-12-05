# r1631c_cmp.py : compare four-factor geometry across three estimators (hi-G lean+T, probe, far)
import json,math,sys,glob
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def wls(xs,ys,se):
    x=np.array(xs); y=np.array(ys); w=1.0/np.array(se)**2
    A=np.column_stack([np.ones(len(x)),x])
    coef=np.linalg.solve(A.T@(w[:,None]*A),A.T@(w*y))
    cov=np.linalg.inv(A.T@(w[:,None]*A))
    chi2=float(np.sum(w*(y-A@coef)**2))
    return float(coef[1]),float(math.sqrt(cov[1,1])),chi2,len(x)-2

hi=json.load(open('logs/r1631b_geo.json'))
probe=json.load(open('logs/r1629a_geo.json'))
far=json.load(open('logs/r1628h_kappa_d4.json'))
fark={int(v['n']):v for v in far}

def get(dic,d,n):
    return dic.get('%d_%d'%(d,n))

ns=[]
for k in hi:
    d,n=[int(q) for q in k.split('_')]
    if d==4: ns.append(n)
ns=sorted(ns)

print('n | hi: G kappa se DA DB rhoE R2r R2p kmin | probe kappa | far kappa exc')
hirows={}
for n in ns:
    v=hi.get('4_%d'%n)
    if not v: continue
    hirows[n]=v
    pv=get(probe,4,n); fv=fark.get(n)
    ps='%.4f'%pv['kappa'] if pv else '-'
    fs='%.4f %.4f'%(fv['kappa'],fv['exc']) if fv else '-'
    print('%2d | %5d %.4f %.4f %.4f %.4f %.4f %.3f %.3f %.4f | %s | %s'%(
        n,v['G'],v['kappa'],v['se']['kappa'],1-abs(v['A']),abs(v['B']),v['rhoE'],v['R2r'],v['R2p'],v['kmin'],ps,fs))

rows_by_n={}
for p in sorted(glob.glob('logs/r1631b_d4_n*.json')):
    for run in json.load(open(p)):
        if isinstance(run,dict) and 'rows' in run:
            rows_by_n.setdefault(int(run['n']),[]).extend(run['rows'])
farC={}
try:
    for v in json.load(open('logs/r1626f_pfdec.json')): farC[int(v['n'])]=v
except Exception as e: print('farC unavailable',e)
print()
print('n | G_hi EX_pf exc_pf C_pf (far C_pf, far G)')
cpf={}
for n in ns:
    rs=rows_by_n.get(n,[])
    if len(rs)<20: continue
    X=np.array([r['X_pf'] for r in rs],float)
    if X.mean()<=0: continue
    exc=float(X.var(ddof=1)/X.mean()**2); C=exc*math.sqrt(n)
    cpf[n]=[len(rs),float(X.mean()),exc,C]
    fc=farC.get(n)
    fcs='far %.4f (G=%d)'%(fc['Cpf'],fc['G']) if fc else '-'
    print('%2d | %5d %9.2f %+.5f %.4f  %s'%(n,len(rs),X.mean(),exc,C,fcs))
json.dump({str(k):v for k,v in cpf.items()},open('logs/r1631c_cpf.json','w'))

print()
tests=[('kappa',lambda v:v['kappa'],'kappa'),('kmin',lambda v:v['kmin'],'kmin'),
       ('1+rhoE',lambda v:1+v['rhoE'],'rhoE'),('1-|corrL|',lambda v:v['kL'],'kL'),
       ('gap',lambda v:v['gap'],'gap'),('R2p',lambda v:v['R2p'],'R2p'),('R2r',lambda v:v['R2r'],'R2r'),
       ('DB',lambda v:abs(v['B']),None)]
fits={}
for nm,fn,sekey in tests:
    xs=[];ys=[];es=[]
    for n,v in hirows.items():
        val=fn(v)
        if val is None or val<=0: continue
        se=v['se'].get(sekey) if sekey else None
        rel=(se/val) if (se and val!=0) else 0.15
        xs.append(math.log(n)); ys.append(math.log(val)); es.append(min(max(rel,0.02),1.0))
    if len(xs)>=3:
        f=wls(xs,ys,es); fits[nm]=list(f)
        print('%-10s hi-G exponent %+0.3f +- %.3f  (chi2 %.1f/%d, %d pts)'%(nm,f[0],f[1],f[2],f[3],len(xs)))
json.dump(fits,open('logs/r1631c_fits.json','w'))

print()
for n in ns:
    pv=get(probe,4,n); v=hirows[n]
    if pv:
        print('n=%2d kappa hi=%.4f (se %.4f) probe=%.4f ratio=%.2f | rhoE hi=%.3f probe=%.3f | DB hi=%.3f probe=%.3f'%(
            n,v['kappa'],v['se']['kappa'],pv['kappa'],pv['kappa']/v['kappa'],v['rhoE'],pv['rhoE'],abs(v['B']),abs(pv['B'])))
if 'kappa' in fits:
    s=fits['kappa'][0]; nmax=max(ns)
    for n in (54,57,60,80,100,150):
        print('  predict kappa(%d) = %.4f'%(n, hirows[nmax]['kappa']*(n/float(nmax))**s))

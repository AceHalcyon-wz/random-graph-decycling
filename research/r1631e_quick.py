# r1631e_quick.py : quick (no-bootstrap) four-factor geometry from hi-G rows
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
by={}
for p in sorted(glob.glob('logs/r1631b_d4_n*.json')):
    for run in json.load(open(p)):
        if isinstance(run,dict) and 'rows' in run:
            by.setdefault(int(run['n']),[]).extend(run['rows'])
def reg(X,y):
    A=np.column_stack([np.ones(len(y)),X])
    c,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    return c[1:],c[0],y-A@c
print('n | G | kappa corr DA DB rhoE R2r R2p kmin | Cpf')
out={}
for n in sorted(by):
    rows=by[n]
    Xr=np.array([r['X_raw'] for r in rows],float); Xp=np.array([r['X_pf'] for r in rows],float)
    ok=(Xr>1)&(Xp>=1); Xr=Xr[ok]; Xp=Xp[ok]; R=[r for r,k in zip(rows,ok) if k]
    T=np.column_stack([[r['T3'] for r in R],[r['T4'] for r in R],[r['T5'] for r in R]]).astype(float)
    x=np.log(Xr); z=np.log(Xp/Xr)
    a,a0,er=reg(T,x); b,b0,ep=reg(T,z)
    xa=T@a; zb=T@b
    Q=float(np.cov(xa,zb,ddof=1)[0,1]); Sa=float(np.var(xa,ddof=1)); Sb=float(np.var(zb,ddof=1))
    Rr=float(np.cov(er,ep,ddof=1)[0,1]); Nr=float(np.var(er,ddof=1)); Np=float(np.var(ep,ddof=1))
    vx=float(np.var(x,ddof=1)); vz=float(np.var(z,ddof=1))
    corr=float(np.cov(x,z,ddof=1)[0,1])/math.sqrt(vx*vz)
    corrL=Q/math.sqrt(Sa*Sb); rhoE=Rr/math.sqrt(Nr*Np); R2r=Sa/vx; R2p=Sb/vz
    A=math.sqrt(max(R2r,0)*max(R2p,0))*corrL; B=math.sqrt(max(1-R2r,0)*max(1-R2p,0))*rhoE
    kmin=1-math.cos(math.acos(min(1,max(-1,math.sqrt(max(R2r,0)))))-math.acos(min(1,max(-1,math.sqrt(max(R2p,0))))))
    exc=float(Xp.var(ddof=1)/Xp.mean()**2)
    out[n]=dict(G=len(x),kappa=1-abs(corr),corr=corr,DA=1-abs(A),DB=abs(B),rhoE=rhoE,R2r=R2r,R2p=R2p,kmin=kmin,Cpf=exc*math.sqrt(n),exc=exc)
    print('%2d |%5d | %.4f %+.3f %.3f %.3f %+.3f %.3f %.3f %.4f | %.4f'%(n,len(x),out[n]['kappa'],corr,out[n]['DA'],out[n]['DB'],rhoE,R2r,R2p,kmin,out[n]['Cpf']))
json.dump({str(k):v for k,v in out.items()},open('logs/r1631e_quick.json','w'))
# WLS fits
def wls(xs,ys,es):
    x=np.array(xs);y=np.array(ys);w=1/np.array(es)**2
    A=np.column_stack([np.ones(len(x)),x])
    c=np.linalg.solve(A.T@(w[:,None]*A),A.T@(w*y)); cov=np.linalg.inv(A.T@(w[:,None]*A))
    chi2=float(np.sum(w*(y-A@c)**2)); return float(c[1]),float(math.sqrt(cov[1,1])),chi2,len(x)-2
print()
for nm,fn in [('kappa',lambda v:v['kappa']),('kmin',lambda v:v['kmin']),('DB',lambda v:v['DB']),('1+rhoE',lambda v:1+v['rhoE']),('gap',lambda v:v['R2r']-v['R2p']),('R2p',lambda v:v['R2p']),('Cpf',lambda v:v['Cpf'])]:
    xs=[];ys=[]
    for n,v in out.items():
        val=fn(v)
        if val>0: xs.append(math.log(n)); ys.append(math.log(val))
    f=wls(xs,ys,[0.10]*len(xs))
    print('%-8s exponent %+0.3f +- %.3f chi2 %.1f/%d'%(nm,f[0],f[1],f[2],f[3]))

# r1629a_geo.py : exact geometric decomposition of the coherence loss kappa
# log X_raw = a.T + eps_r  (std: alpha = sqrt(R2r) fraction)   log p = b.T + eps_p (gamma)
# T=(T3,T4,T5)
#  corr(x,z) = cos(phi_r)cos(phi_p) corrL + sin(phi_r)sin(phi_p) rhoE        [exact in-sample]
#           = A + B
#  |corr| <= cos(phi_r - phi_p)  ==>  kappa >= kmin := 1-cos(phi_r-phi_p)
#  kappa = 1 - |A| - |B| when A,B have the same sign (d=4: both negative)
import json,glob,sys,os,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng=np.random.default_rng(20261024)

def load_sets():
    sets={}
    for p in sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_*.json'))+sorted(glob.glob('logs/r1631b_d4_n*.json')):
        try: d=json.load(open(p))
        except Exception: continue
        runs = d if isinstance(d,list) else [d]
        for run in runs:
            if not (isinstance(run,dict) and 'rows' in run and run['rows']): continue
            n=int(run['n']); dd=3 if 'd3' in os.path.basename(p) else 4
            sets.setdefault((dd,n),[]).extend(run['rows'])
    return sets

def reg(X,y):
    A=np.column_stack([np.ones(len(y)),X])
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    return coef[1:],coef[0],y-A@coef

def decompose(rows):
    Xr=np.array([r['X_raw'] for r in rows],float)
    Xp=np.array([r['X_pf'] for r in rows],float)
    T=np.column_stack([[r['T3'] for r in rows],[r['T4'] for r in rows],[r['T5'] for r in rows]]).astype(float)
    ok=(Xr>1)&(Xp>=1)
    x=np.log(Xr[ok]); z=np.log(Xp[ok]/Xr[ok]); T=T[ok]
    G=len(x)
    a,a0,er=reg(T,x); b,b0,ep=reg(T,z)
    xa=T@a; zb=T@b
    Q=float(np.cov(xa,zb,ddof=1)[0,1]); Sa=float(np.var(xa,ddof=1)); Sb=float(np.var(zb,ddof=1))
    R=float(np.cov(er,ep,ddof=1)[0,1]); Nr=float(np.var(er,ddof=1)); Np=float(np.var(ep,ddof=1))
    vx=float(np.var(x,ddof=1)); vz=float(np.var(z,ddof=1))
    corr=float(np.cov(x,z,ddof=1)[0,1])/math.sqrt(vx*vz)
    corrL=Q/math.sqrt(Sa*Sb)
    rhoE=R/math.sqrt(Nr*Np) if (Nr>0 and Np>0) else float('nan')
    R2r=Sa/vx; R2p=Sb/vz
    al=math.sqrt(max(R2r,0)); ga=math.sqrt(max(R2p,0))
    A=al*ga*corrL
    B=math.sqrt(max(1-R2r,0)*max(1-R2p,0))*rhoE
    phir=math.acos(min(1,max(-1,al))); phip=math.acos(min(1,max(-1,ga)))
    kmin=1-math.cos(phir-phip)
    Sig=np.cov(T,rowvar=False,ddof=1)
    L=np.linalg.cholesky(Sig)
    u=L@a; w=L@b
    cu=float(u@w/math.sqrt((u@u)*(w@w)))
    theta=math.degrees(math.acos(max(-1,min(1,cu))))
    cpt=math.copysign(1,cu) if cu!=0 else 1.0
    return dict(n=int(rows[0]['n']),G=G,
        sd_x=math.sqrt(vx),sd_z=math.sqrt(vz),vx=vx,vz=vz,
        corr=corr,corrL=corrL,rhoE=rhoE,cu=cu,theta=theta,
        A=A,B=B,closure=abs(corr-(A+B)),
        R2r=R2r,R2p=R2p,gap=R2r-R2p,
        kappa=1-abs(corr),kL=1-abs(corrL),kmin=kmin,
        Sa=Sa,Sb=Sb,Nr=Nr,Np=Np,Q=Q,R=R,
        a=[float(t) for t in a],b=[float(t) for t in b],
        T3sd=float(np.std(T[:,0],ddof=1)),T4sd=float(np.std(T[:,1],ddof=1)),T5sd=float(np.std(T[:,2],ddof=1)),
        T3m=float(np.mean(T[:,0])),T4m=float(np.mean(T[:,1])),T5m=float(np.mean(T[:,2])))

def boot(rows,nb=300):
    keys=['kappa','kL','kmin','theta','corr','corrL','rhoE','R2r','R2p','gap']
    vals={k:[] for k in keys}
    G=len(rows)
    for _ in range(nb):
        sub=[rows[i] for i in rng.integers(0,G,G)]
        try: d=decompose(sub)
        except Exception: continue
        for k in keys:
            if np.isfinite(d[k]): vals[k].append(d[k])
    return {k:(float(np.std(v,ddof=1)) if len(v)>5 else float('nan')) for k,v in vals.items()}

def main():
    sets=load_sets()
    out={}
    print('%-2s %-3s %6s %7s %7s %7s %7s %7s %7s %7s %7s %7s'%('d','n','G','kappa','kmin','corr','corrL','theta','rhoE','R2r','R2p','gap'))
    for (dd,n) in sorted(sets):
        rows=sets[(dd,n)]
        if len(rows)<20: continue
        d=decompose(rows)
        if d['G']<20: continue
        d['se']=boot(rows,200)
        out['%d_%d'%(dd,n)]=d
        print('%-2d %-3d %6d %7.4f %7.4f %7.4f %7.4f %7.2f %7.4f %7.4f %7.4f %7.4f'%(dd,n,d['G'],d['kappa'],d['kmin'],d['corr'],d['corrL'],d['theta'],d['rhoE'],d['R2r'],d['R2p'],d['gap']))
        print('     a=(%+.4f,%+.4f,%+.4f) b=(%+.4f,%+.4f,%+.4f) A=%+.4f B=%+.4f closure=%.1e'%(d['a'][0],d['a'][1],d['a'][2],d['b'][0],d['b'][1],d['b'][2],d['A'],d['B'],d['closure']))
        print('     se: kappa %.4f kmin %.4f theta %.2f rhoE %.4f R2r %.4f R2p %.4f gap %.4f'%(d['se']['kappa'],d['se']['kmin'],d['se']['theta'],d['se']['rhoE'],d['se']['R2r'],d['se']['R2p'],d['se']['gap']))
    json.dump(out,open('logs/r1631b_geo.json','w'),indent=1)
    def fit(fn,dd,nmin=24):
        xs=[];ys=[];es=[]
        for k,v in out.items():
            dv,n=[int(q) for q in k.split('_')]
            if dv!=dd or n<nmin: continue
            val=fn(v)
            if val is None or not np.isfinite(val) or val<=0: continue
            xs.append(math.log(n)); ys.append(math.log(val)); es.append(0.15)
        if len(xs)<3: return None
        xs=np.array(xs);ys=np.array(ys);w=np.ones(len(xs))/0.15**2
        A=np.column_stack([np.ones(len(xs)),xs])
        coef=np.linalg.solve(A.T@(w[:,None]*A),A.T@(w*ys))
        return coef[1],math.sqrt(np.linalg.inv(A.T@(w[:,None]*A))[1,1]),len(xs)
    print()
    tests=[('kappa',lambda v:v['kappa']),('kmin',lambda v:v['kmin']),('1+rhoE',lambda v:1+v['rhoE']),
           ('1-|corrL|',lambda v:v['kL']),('theta',lambda v:v['theta']),('gap',lambda v:v['gap']),
           ('R2r',lambda v:v['R2r']),('R2p',lambda v:v['R2p']),('sqrt vz',lambda v:math.sqrt(v['vz'])),('sqrt vx',lambda v:math.sqrt(v['vx']))]
    for nm,fn in tests:
        for dd in (4,3):
            r=fit(fn,dd)
            if r: print('%-10s d=%d exponent %+0.3f +- %.3f  (%d pts)'%(nm,dd,r[0],r[1],r[2]))
    # additive deficit check for d=4
    print()
    print('d=4 additive check  kappa ?= (1-|A|) - |B|   |  |A|  |B|  kappa  residual')
    for k,v in sorted(out.items()):
        dv,n=[int(q) for q in k.split('_')]
        if dv!=4: continue
        lhs=v['kappa']; rhs=(1-abs(v['A']))-abs(v['B'])
        print('  n=%2d |A|=%.4f |B|=%.4f kappa=%.4f pred=%.4f resid=%+.1e'%(n,abs(v['A']),abs(v['B']),lhs,rhs,lhs-rhs))
if __name__=='__main__':
    main()
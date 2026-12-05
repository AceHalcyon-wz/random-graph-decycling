# r1629b_fits.py : weighted power-law fits of the four-factor anatomy (uses bootstrap SEs)
import json,sys,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
G=json.load(open('logs/r1629a_geo.json'))

def series(dd,fn,sefn=None):
    xs=[];ys=[];es=[];ns=[]
    for k,v in G.items():
        d,n=[int(q) for q in k.split('_')]
        if d!=dd: continue
        val=fn(v)
        if val is None or not np.isfinite(val) or val<=0: continue
        se=sefn(v) if sefn else None
        rel=(se/val) if (se is not None and np.isfinite(se) and se>0) else 0.15
        xs.append(math.log(n)); ys.append(math.log(val)); es.append(min(max(rel,0.02),1.0)); ns.append(n)
    return np.array(xs),np.array(ys),np.array(es),ns

def wls(xs,ys,es):
    w=1.0/es**2
    A=np.column_stack([np.ones(len(xs)),xs])
    coef=np.linalg.solve(A.T@(w[:,None]*A),A.T@(w*ys))
    cov=np.linalg.inv(A.T@(w[:,None]*A))
    res=ys-A@coef
    chi2=float(np.sum(w*res**2))
    return float(coef[1]),float(math.sqrt(cov[1,1])),chi2,len(xs)-2

def DA(v):
    R2r,R2p,cL=v['R2r'],v['R2p'],v['corrL']
    return 1-abs(math.sqrt(max(R2r,0)*max(R2p,0))*cL)
def DA_se(v):
    R2r,R2p,cL=v['R2r'],v['R2p'],v['corrL']; s=v['se']
    prod=math.sqrt(max(R2r,1e-12)*max(R2p,1e-12))*cL
    rel=math.sqrt((s['R2r']/(2*R2r))**2+(s['R2p']/(2*R2p))**2+(s['corrL']/cL)**2) if cL!=0 else 0.2
    return abs(prod)*rel
def DB(v): return abs(v['B'])
def DB_se(v):
    R2r,R2p,rE=v['R2r'],v['R2p'],v['rhoE']; s=v['se']
    f=math.sqrt(max(1-R2r,1e-12)*max(1-R2p,1e-12))
    rel=math.sqrt((s['R2r']/(2*max(1-R2r,1e-9)))**2+(s['R2p']/(2*max(1-R2p,1e-9)))**2+(s['rhoE']/rE)**2) if rE!=0 else 0.3
    return abs(f*rE)*rel

tests=[
 ('kappa',      lambda v:v['kappa'],      lambda v:v['se']['kappa']),
 ('kmin',       lambda v:v['kmin'],       lambda v:v['se']['kmin']),
 ('DA=1-|A|',   DA,                       DA_se),
 ('DB=|B|',     DB,                       DB_se),
 ('1+rhoE',     lambda v:1+v['rhoE'],     lambda v:v['se']['rhoE']),
 ('gap=R2r-R2p',lambda v:v['gap'],        lambda v:v['se']['gap']),
 ('1-|corrL|',  lambda v:v['kL'],         lambda v:v['se']['kL']),
 ('R2p',        lambda v:v['R2p'],        lambda v:v['se']['R2p']),
 ('R2r',        lambda v:v['R2r'],        lambda v:v['se']['R2r']),
]
for dd in (4,3):
    print('==== d=%d ===='%dd)
    for nm,fn,sn in tests:
        xs,ys,es,ns=series(dd,fn,sn)
        if len(xs)<3: print('  %-13s few pts'%nm); continue
        sl,se,chi2,dof=wls(xs,ys,es)
        print('  %-13s exponent %+0.3f +- %.3f   chi2=%.1f/%d   n=%s'%(nm,sl,se,chi2,dof,ns))
    print()

# comparison of probe-based kappa vs far-series kappa at same n
print('probe-vs-far kappa (d=4):')
far={24:0.1901,27:0.1901,30:0.1592,33:0.1620,36:0.1359,39:0.1147,42:0.1030,45:0.0948,48:0.0968,51:0.0915}
for k,v in sorted(G.items()):
    d,n=[int(q) for q in k.split('_')]
    if d!=4: continue
    print('  n=%2d probe G=%4d kappa=%.4f+-%.4f   far kappa=%s'%(n,v['G'],v['kappa'],v['se']['kappa'],('%.4f'%far[n]) if n in far else '-'))
# two-stage summary table
print()
print('%3s %6s %7s %7s %7s %7s | %7s'%('n','G','kappa','DA','DB','kmin','kappa-kmin'))
for k,v in sorted(G.items()):
    d,n=[int(q) for q in k.split('_')]
    if d!=4: continue
    print('%3d %6d %7.4f %7.4f %7.4f %7.4f | %7.4f'%(n,v['G'],v['kappa'],DA(v),DB(v),v['kmin'],v['kappa']-v['kmin']))

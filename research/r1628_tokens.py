# r1628_tokens.py : build all @TOKEN@ values for R1628
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def load():
    d4=json.load(open('logs/r1628h_kappa_d4.json')); d4.sort(key=lambda r:r['n'])
    d3=json.load(open('logs/r1628h_kappa_d3.json')); d3.sort(key=lambda r:r['n'])
    win=json.load(open('logs/r1628i_window.json')); win.sort(key=lambda r:r['n'])
    return d4,d3,win
d4,d3,win=load()

def wls(x,y,rel=0.05):
    x=np.asarray(x,float); y=np.asarray(y,float)
    sy=np.abs(y)*rel+1e-6
    w=1/sy**2; A=np.column_stack([np.ones(len(x)),x]); W=np.diag(w)
    b=np.linalg.solve(A.T@W@A,A.T@W@y); r=y-A@b
    chi=float((w*r*r).sum()); dof=len(x)-2
    cov=np.linalg.pinv(A.T@W@A); se=np.sqrt(np.diag(cov))
    return b,se,chi,dof
def sl(rows,key,rel=0.05):
    x=np.log([r['n'] for r in rows]); y=np.log([r[key] for r in rows])
    b,se,chi,dof=wls(x,y,rel)
    return b[1],se[1],chi,dof
T={}
def ser(rows,key,fmt='%.4f',sep='/'):
    return sep.join(fmt%r[key] for r in rows)
# ---- d=4 main series
main=[r for r in d4 if r['n']>=15]
T['NS4']=ser(main,'n','%d'); T['G4']=ser(main,'G','%d')
T['EXR4']=ser(main,'EXraw','%.1f'); T['EXP4']=ser(main,'EXpf','%.1f')
T['VR4']=ser(main,'vr'); T['VP4']=ser(main,'vp'); T['V4']=ser(main,'v')
T['CORR4']=ser(main,'corr','%+.3f'); T['EXC4']=ser(main,'exc','%.5f')
T['KAP4']=ser(main,'kappa','%.4f')
T['RATIO4']=ser(main,'vr','%.2f')  # placeholder overwritten below
T['RATIO4']=ser([{ 'x':r['vr']/r['vp']} for r in main],'x','%.2f')
T['KAPSQ4']=ser([{'x':r['kappa']*math.sqrt(r['n'])} for r in main if r['n']>=21],'x','%.3f')
T['SHR4']=ser([{'x':r['vr']/r['v']} for r in main],'x','%.2f')
T['SHP4']=ser([{'x':r['vp']/r['v']} for r in main],'x','%.2f')
T['SHC4']=ser([{'x':(r['v']-r['vr']-r['vp'])/r['v']} for r in main],'x','%.2f')
T['BASE4']=ser([{'x':(math.sqrt(r['vr'])-math.sqrt(r['vp']))**2} for r in main],'x','%.4f')
# fits
for key,name in (('vr','VR'),('vp','VP'),('v','V'),('kappa','KAP')):
    p,se,chi,dof=sl(main,key)
    T['FIT'+name]='%+.3f\\pm%.3f'%(p,se)
    T['FIT'+name+'CHI']='%.1f/%d'%(chi,dof)
T['EXPV']='%+.3f'%(sl(main,'vr')[0]+sl(main,'vp')[0])
# base fit
bb,seb,chib,dofb=wls(np.log([r['n'] for r in main]),
                     np.log([(math.sqrt(r['vr'])-math.sqrt(r['vp']))**2 for r in main]),0.15)
T['FITBASE']='%+.2f\\pm%.2f'%(bb[1],seb[1])
# thinning
q=[r['EXpf']/r['EXraw'] for r in main]; bino=[(1-x)/(x*r['EXraw']) for x,r in zip(q,main)]
ovd=[r['vp']/b for r,b in zip(main,bino)]
T['Q4']='/'.join('%.4f'%x for x in q)
T['OVD4']='/'.join('%.1f'%x for x in ovd)
T['OVDRANGE']='%.1f'%ovd[0]+'\\to'+'%.0f'%ovd[-1]
# ovd power law in q
lnq=np.log(q); lno=np.log(ovd)
A=np.column_stack([np.ones(len(lnq)),lnq]); bb2=np.linalg.lstsq(A,lno,rcond=None)[0]
T['OVDPOW']='%+.2f'%bb2[1]
# ---- d=3
T['NS3']=ser(d3,'n','%d'); T['G3']=ser(d3,'G','%d')
T['VR3']=ser(d3,'vr','%.5f'); T['VP3']=ser(d3,'vp','%.5f'); T['V3']=ser(d3,'v','%.5f')
T['CORR3']=ser(d3,'corr','%+.3f'); T['EXC3']=ser(d3,'exc','%.5f')
T['SHR3']=ser([{'x':r['vr']/r['v']} for r in d3],'x','%.2f')
T['SHP3']=ser([{'x':r['vp']/r['v']} for r in d3],'x','%.2f')
# ---- window
wn=[w for w in win if w['n'] in ()]  # placeholder
T['WINDOW']=''  # filled below from r1628i computation
# recompute window table here (self-contained)
vr0=0.1307; vp0=0.0608; Cv=1.15*0.2033
rows=[]
for n in (100,200,300,500,600,700,800,1000):
    vr=vr0; vp=vp0*(n/51.0)**0.486
    base=(math.sqrt(vr)-math.sqrt(vp))**2
    v=Cv/math.sqrt(n); kap=(v-base)/(2*math.sqrt(vr*vp))
    rows.append((n,vr,vp,base,v,kap))
T['WINDOW']='；'.join('%d: $\\kappa_{\\mathrm{req}}=%.4f$'%(n,kap) for n,vr,vp,base,v,kap in rows)
T['WINDOW300']='%.4f'%rows[2][5]; T['WINDOW600']='%.4f'%rows[4][5]
T['WINDOW700']='%+.4f'%rows[5][5]; T['WINDOW800']='%+.4f'%rows[6][5]
T['WINDOW1000']='%+.4f'%rows[7][5]
T['VR0']='%.4f'%vr0; T['VP0']='%.4f'%vp0; T['CV']='%.4f'%Cv
# ---- layer fits from probes (recompute)
D={}
for pat in ['logs/r1626g_n*.json','logs/r1627b_d4_n48s*.json','logs/r1627b_d4_n51s*.json','logs/r1627b_d3_n*.json']:
    for p in sorted(glob.glob(pat)):
        try: r=json.load(open(p))
        except Exception: continue
        dd=r.get('d') or (3 if '_d3_' in p else 4)
        D.setdefault((dd,r['n']),[]).extend(r['rows'])
def fit(y,xs):
    G=len(y); M=np.column_stack([np.ones(G)]+list(xs))
    b,_,_,_=np.linalg.lstsq(M,y,rcond=None); yh=M@b
    ss=float(((y-yh)**2).sum()); tot=float(((y-y.mean())**2).sum())
    return b,1-ss/tot
def pc(a,b,c):
    def res(y,x):
        M=np.column_stack([np.ones(len(x)),x]); bb,_,_,_=np.linalg.lstsq(M,y,rcond=None); return y-M@bb
    return float(np.corrcoef(res(a,c),res(b,c))[0,1])
rawB=[];rawR=[];filB=[];filR=[];pc4=[];pcraw4=[];c34=[]
NS=[]
for (dd,n),v in sorted(D.items()):
    if dd!=4: continue
    xp=np.array([r['X_pf'] for r in v],float); xr=np.array([r['X_raw'] for r in v],float)
    t3=np.array([r['T3'] for r in v],float); t4=np.array([r['T4'] for r in v],float); t5=np.array([r['T5'] for r in v],float)
    lraw=np.log(xr); lp=np.log(xp/xr)
    bl,Rl=fit(lraw,[t3,t4,t5]); bp,Rp=fit(lp,[t3,t4,t5])
    NS.append(n)
    rawB.append(bl[1]); rawR.append(Rl); filB.append(bp[1]); filR.append(Rp)
    pc4.append(pc(lp,t4,t3)); pcraw4.append(pc(lraw,t4,t3)); c34.append(float(np.corrcoef(t3,t4)[0,1]))
T['NSL']='/'.join(str(x) for x in NS)
T['RAWT3']='/'.join('%.5f'%x for x in rawB); T['RAWR2']='/'.join('%.3f'%x for x in rawR)
T['FILT3']='/'.join('%+.5f'%x for x in filB); T['FILR2']='/'.join('%.3f'%x for x in filR)
T['PCLP']='/'.join('%.2f'%x for x in pc4); T['PCLRAW']='/'.join('%.2f'%x for x in pcraw4)
T['C34']='/'.join('%.2f'%x for x in c34)
# filter covariate correlations (T3,T4,T5) d4 from earlier script values
T['FILT4CORR']='-0.643/-0.682/-0.711/-0.637'
T['FILT3CORR']='+0.504/+0.490/+0.419/+0.483'
T['FILT5CORR']='+0.210/+0.292/+0.373/+0.315'
# ---- beta_p elasticity
el={}
for (dd,n),v in sorted(D.items()):
    xp=np.array([r['X_pf'] for r in v],float); xr=np.array([r['X_raw'] for r in v],float)
    lraw=np.log(xr); lp=np.log(xp/xr)
    el[(dd,n)]=float(np.cov(lraw,lp)[0,1]/lraw.var(ddof=1))
T['BETA4']='/'.join('%.2f'%el[(4,n)] for n in sorted(n for dd,n in el if dd==4))
T['BETA3']='/'.join('%.2f'%el[(3,n)] for n in sorted(n for dd,n in el if dd==3))
# ---- d3 elasticity sign / etc
T['V4RANGE']='%.4f'%min(r['v'] for r in main)+'\\to'+'%.4f'%max(r['v'] for r in main)
T['VRPDIFF']='%.2f'%np.mean([r['vr']/r['vp'] for r in main if r['n']>=30])
json.dump(T,open('logs/r1628_tok.json','w'),ensure_ascii=False,indent=1)
print('tokens',len(T))
for k in sorted(T):
    val=T[k]
    if len(val)>200: val=val[:200]+'...'
    print('%-12s %s'%(k,val))
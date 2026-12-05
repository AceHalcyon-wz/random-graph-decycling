# r1627_tokens.py : compute all @TOKEN@ values for R1627 text -> logs/r1627_tok.json
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def collect():
    D={}
    for p in sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_d4_n48s*.json'))+sorted(glob.glob('logs/r1627b_d4_n51s*.json'))+sorted(glob.glob('logs/r1627b_d3_n*.json')):
        try: r=json.load(open(p))
        except Exception: continue
        d=r.get('d') or (3 if '_d3_' in p else 4)
        D.setdefault((d,r['n']),[]).extend(r['rows'])
    return D

def wmean(vals,sds):
    w=1/np.array(sds,float)**2
    m=(w*np.array(vals,float)).sum()/w.sum()
    chi2=float((w*(np.array(vals,float)-m)**2).sum())
    return float(m),float(math.sqrt(1/w.sum())),chi2,len(vals)-1

def rank(x):
    o=np.argsort(x,kind='mergesort'); rx=np.empty(len(x)); rx[o]=np.arange(len(x)); return rx

def fit(y,x):
    G=len(y); X=np.column_stack([np.ones(G),x]); b=np.linalg.lstsq(X,y,rcond=None)[0]
    yh=X@b; ss=((y-yh)**2).sum(); resid=math.sqrt(ss/max(1,G-2))
    se=resid/math.sqrt(((x-x.mean())**2).sum()); R2=1-ss/((y-y.mean())**2).sum()
    return float(b[1]),float(se),float(R2)

def analyse(rows,n):
    xp=np.array([r['X_pf'] for r in rows],float)
    xr=np.array([r['X_raw'] for r in rows],float)
    xc=np.array([r['X_c1'] for r in rows],float)
    xa=xr-xp
    t3=np.array([r['T3'] for r in rows],float); t4=np.array([r['T4'] for r in rows],float)
    t5=np.array([r['T5'] for r in rows],float); mu=np.array([r['mu_e'] for r in rows],float)
    G=len(rows)
    lp=np.log(np.maximum(xp,1e-9)); lr=np.log(np.maximum(xr,1e-9)); lc=np.log(np.maximum(xc,1e-9))
    la=np.log(np.maximum(xa,1e-9)) if xa.min()>0 else None
    exc=float(xp.var(ddof=1)/xp.mean()**2)
    a,ase,R2=fit(lp,t3); ar,arse,R2r=fit(lr,t3)
    t3v=float(t3.var(ddof=1)); t3m=float(t3.mean())
    excT3=a*a*t3v
    # mediation
    X=np.column_stack([np.ones(G),t3,mu]); bm=np.linalg.lstsq(X,lp,rcond=None)[0]
    med=1-bm[1]/a if abs(a)>1e-12 else float('nan')
    o=dict(n=n,G=G,EXpf=float(xp.mean()),exc=exc,Cpf=exc*math.sqrt(n),sdl=float(lp.std(ddof=1)),
           corr=float(np.corrcoef(lp,t3)[0,1]),spear=float(np.corrcoef(rank(lp),rank(t3))[0,1]),
           a=a,ase=ase,R2=R2,a_raw=ar,ase_raw=arse,R2_raw=R2r,
           t3m=t3m,t3v=t3v,fano=t3v/t3m,
           excT3=excT3,CT3=excT3*math.sqrt(n),share=excT3/exc,
           corr_t4=float(np.corrcoef(lp,t4)[0,1]),corr_t5=float(np.corrcoef(lp,t5)[0,1]),
           corr_mu=float(np.corrcoef(lp,mu)[0,1]),corr_t3mu=float(np.corrcoef(t3,mu)[0,1]),
           med=float(med),corr_c1=float(np.corrcoef(lc,t3)[0,1]),
           corr_an=float(np.corrcoef(la,t3)[0,1]) if la is not None else float('nan'),
           mu_mean=float(mu.mean()),mu_sd=float(mu.std(ddof=1)))
    return o

def main():
    D=collect()
    A={k:analyse(v,k[1]) for k,v in D.items()}
    T={}
    def row4(o):
        return '%d；%d；%.1f；$%.5f$；%.4f；$%+.3f$；%.4f；%.5f；%.3f；%.3f'%(o['n'],o['G'],o['EXpf'],o['exc'],o['Cpf'],o['corr'],-o['a'],o['ase'],o['R2'],o['t3v'])
    def row3(o):
        return '%d；%d；%.1f；$%.5f$；%.4f；$%+.3f$；%.4f；%.5f；%.3f；%.3f；%.3f'%(o['n'],o['G'],o['EXpf'],o['exc'],o['Cpf'],o['corr'],-o['a'],o['ase'],o['R2'],o['t3m'],o['t3v'])
    d4=sorted([k for k in A if k[0]==4],key=lambda k:k[1]); d3=sorted([k for k in A if k[0]==3],key=lambda k:k[1])
    T['NPTS4']='%d'%len(d4); T['NPTS3']='%d'%len(d3)
    T['NRANGE4']='$n=%d$–$%d$'%(min(k[1] for k in d4),max(k[1] for k in d4))
    T['NRANGE3']='$n=%d$–$%d$'%(min(k[1] for k in d3),max(k[1] for k in d3))
    T['TABD4']='。'.join(row4(A[k]) for k in d4)
    T['TABD3']='。'.join(row3(A[k]) for k in d3)
    T['GEX4']='/'.join('%d'%A[k]['G'] for k in d4); T['GEX3']='/'.join('%d'%A[k]['G'] for k in d3)
    T['CORRLIST4']='/'.join('%.3f'%A[k]['corr'] for k in d4)
    T['SPEARLIST4']='/'.join('%.3f'%A[k]['spear'] for k in d4)
    T['R2LIST4']='/'.join('%.3f'%A[k]['R2'] for k in d4)
    T['ALIST4']='/'.join('%.5f'%(-A[k]['a']) for k in d4)
    T['ASELIST4']='/'.join('%.5f'%A[k]['ase'] for k in d4)
    T['T3VLIST4']='/'.join('%.3f'%A[k]['t3v'] for k in d4)
    T['T3MLIST4']='/'.join('%.3f'%A[k]['t3m'] for k in d4)
    T['FANOLIST4']='/'.join('%.3f'%A[k]['fano'] for k in d4)
    T['T4CORRLIST']='/'.join('%+.3f'%A[k]['corr_t4'] for k in d4)
    T['T5CORRLIST']='/'.join('%+.3f'%A[k]['corr_t5'] for k in d4)
    T['MUCORRLIST']='/'.join('%+.3f'%A[k]['corr_mu'] for k in d4)
    T['T3MUCORRLIST']='/'.join('%+.3f'%A[k]['corr_t3mu'] for k in d4)
    T['MEDLIST']='/'.join('%.4f'%A[k]['med'] for k in d4)
    T['RAWALIST']='/'.join('%.5f'%(-A[k]['a_raw']) for k in d4)
    T['RAWR2LIST']='/'.join('%.3f'%A[k]['R2_raw'] for k in d4)
    T['ANOMCORRLIST']='/'.join('%+.3f'%A[k]['corr_an'] for k in d4)
    T['C1CORRLIST']='/'.join('%+.3f'%A[k]['corr_c1'] for k in d4)
    T['EXTLIST4']='/'.join('%.5f'%A[k]['exc'] for k in d4)
    T['EXTT3LIST4']='/'.join('%.5f'%A[k]['excT3'] for k in d4)
    T['SHARELIST4']='/'.join('%.3f'%A[k]['share'] for k in d4)
    T['CT3LIST4']='/'.join('%.4f'%A[k]['CT3'] for k in d4)
    T['CPFLIST4']='/'.join('%.4f'%A[k]['Cpf'] for k in d4)
    m4,se4,chi4,dof4=wmean([A[k]['CT3'] for k in d4],[0.10*A[k]['CT3'] for k in d4])
    T['CT3WT4']='%.4f'%m4; T['CT3WT4SE']='%.4f'%se4; T['CT3WT4CHI']='%.1f/%d'%(chi4,dof4)

    T['CPFWT4']='%.4f'%float(np.mean([A[k]['Cpf'] for k in d4]))
    T['SHARE4']='%.3f'%(m4/float(np.mean([A[k]['Cpf'] for k in d4])))
    T['CRES4']='%.4f'%(float(np.mean([A[k]['Cpf'] for k in d4]))-m4)
    # gamma fit d4 and d3
    for d,tag in ((4,'4'),(3,'3')):
        ks=sorted([k for k in A if k[0]==d],key=lambda k:k[1])
        ks=[k for k in ks if A[k]['G']>=150]
        if len(ks)<2: continue
        ns=np.array([k[1] for k in ks],float); As=np.array([-A[k]['a'] for k in ks]); SEs=np.array([A[k]['ase'] for k in ks])
        w=1/SEs**2; X=np.column_stack([np.ones(len(ns)),np.log(ns)]); Wm=np.diag(w)
        coef=np.linalg.solve(X.T@Wm@X,X.T@Wm@np.log(As)); yh=X@coef
        chi=float((w*(np.log(As)-yh)**2).sum()); cov=np.linalg.inv(X.T@Wm@X)
        T['A_FIT'+tag]='%.4f'%math.exp(coef[0]); T['GAMMA'+tag]='%.3f'%(-coef[1]); T['GAMMASE'+tag]='%.3f'%math.sqrt(cov[1,1]); T['GAMMACHI'+tag]='%.1f/%d'%(chi,len(ns)-2)
        T['GAMMAN'+tag]='%d'%len(ks)
        for gam in (0.0,0.25):
            vals=[-A[k]['a']*k[1]**gam for k in ks]
            T['GSCAN%s_%d'%(tag,int(gam*100))]='%.4f±%.4f'%(float(np.mean(vals)),float(np.std(vals,ddof=1)))
    # d3 specifics
    m3,se3,chi3,dof3=wmean([A[k]['excT3'] for k in d3],[0.15*A[k]['excT3'] for k in d3])
    T['EXCT3WT3']='%.5f'%m3; T['EXCT3WT3SE']='%.5f'%se3; T['EXCT3WT3CHI']='%.1f/%d'%(chi3,dof3)
    T['SHARELIST3']='/'.join('%.3f'%A[k]['share'] for k in d3)
    T['ALIST3']='/'.join('%.5f'%(-A[k]['a']) for k in d3)
    T['T3VLIST3']='/'.join('%.3f'%A[k]['t3v'] for k in d3)
    T['T3MLIST3']='/'.join('%.3f'%A[k]['t3m'] for k in d3)
    T['CORRLIST3']='/'.join('%.3f'%A[k]['corr'] for k in d3)
    T['CT3LIST3']='/'.join('%.4f'%A[k]['CT3'] for k in d3)
    T['EXCT3LIST3']='/'.join('%.5f'%A[k]['excT3'] for k in d3)
    T['T4CORRLIST3']='/'.join('%+.3f'%A[k]['corr_t4'] for k in d3)

    # ---- d3 table restricted to G>=150, weak rows listed separately
    d3w=[k for k in d3 if A[k]['G']>=150]; d3x=[k for k in d3 if A[k]['G']<150]
    T['TABD3']='。'.join(row3(A[k]) for k in d3w); T['NPT3W']='%d'%len(d3w)
    T['NRANG3W']='$n=%d$–$%d$'%(min(k[1] for k in d3w),max(k[1] for k in d3w))
    T['D3WEAK']='；'.join('$n=%d$（$G=%d$）：exc$=%.5f$、a$=%.4f$、T3var$=%.3f$'%(k[1],A[k]['G'],A[k]['exc'],-A[k]['a'],A[k]['t3v']) for k in d3x) or '（无）'
    T['ALIST3']='/'.join('%.5f'%(-A[k]['a']) for k in d3w)
    T['T3VLIST3']='/'.join('%.3f'%A[k]['t3v'] for k in d3w)
    T['T3MLIST3']='/'.join('%.3f'%A[k]['t3m'] for k in d3w)
    T['CORRLIST3']='/'.join('%.3f'%A[k]['corr'] for k in d3w)
    T['SHARELIST3']='/'.join('%.3f'%A[k]['share'] for k in d3w)
    T['CT3LIST3']='/'.join('%.4f'%A[k]['CT3'] for k in d3w)
    T['EXCT3LIST3']='/'.join('%.5f'%A[k]['excT3'] for k in d3w)
    T['T4CORRLIST3']='/'.join('%+.3f'%A[k]['corr_t4'] for k in d3w)
    T['EXTLIST3']='/'.join('%.5f'%A[k]['exc'] for k in d3w)
    T['CPFLIST3']='/'.join('%.4f'%A[k]['Cpf'] for k in d3w)
    T['GEX3']='/'.join('%d'%A[k]['G'] for k in d3w); T['GEX4']='/'.join('%d'%A[k]['G'] for k in d4)
    # gamma ranges
    for tag in ('3','4'):
        g=float(T['GAMMA'+tag]); s=float(T['GAMMASE'+tag])
        T['GAMMARANGE'+tag]='$%.3f$–$%.3f$'%(max(0.0,g-s),g+s)
    # ---- far-series tokens (from logs/r1626f_pfdec.json)
    FD=json.load(open('logs/r1626f_pfdec.json'))
    fd4={r['n']:r for r in FD['4']}; fd3={r['n']:r for r in FD['3']}
    def fwt(rows,key):
        v=[r[key] for r in rows]; w=[1/max(r['se_pf'],1e-9)**2*0+1 for r in rows]
        return float(np.mean(v))
    T['FAR48G']='%d'%fd4[48]['G']; T['FAR48EXC']='%.5f'%fd4[48]['e_pf']; T['FAR48CPF']='%.4f'%fd4[48]['Cpf']
    T['FAR51G']='%d'%fd4[51]['G']; T['FAR51EXC']='%.5f'%fd4[51]['e_pf']; T['FAR51CPF']='%.4f'%fd4[51]['Cpf']
    T['FAR51SE']='%.5f'%fd4[51]['se_pf']; T['FAR51C1']='%.3f'%fd4[51]['C1']; T['FAR51F1']='%.4f'%fd4[51]['F1']
    T['FAR51OWN1']='%+.5f'%fd4[51]['own1']; T['FAR51OWN2']='%+.5f'%fd4[51]['own2']; T['FAR51CR']='%+.5f'%fd4[51]['cr']
    ns4=[n for n in sorted(fd4) if n>=12]; v4=[fd4[n]['Cpf'] for n in ns4]
    T['CPF14']='%.4f'%float(np.mean(v4)); T['CPF14N']='%d'%len(v4)
    low=[fd4[n]['Cpf'] for n in ns4 if n<=39]; hi=[fd4[n]['Cpf'] for n in ns4 if n>=42]
    T['CPFLOW']='%.4f'%float(np.mean(low)); T['CPFHIGH']='%.4f'%float(np.mean(hi))
    T['CPFLOWN']='%d'%len(low); T['CPFHIGHN']='%d'%len(hi)
    ns3=[n for n in sorted(fd3)]; T['D3CPFWT']='%.4f'%float(np.mean([fd3[n]['Cpf'] for n in ns3])); T['D3CPFWTRANGE']='%.4f$–$%.4f'%(min(fd3[n]['Cpf'] for n in ns3),max(fd3[n]['Cpf'] for n in ns3))
    T['D3CPFN']='%d'%len(ns3)
    T['D3NMAX']='%d'%max(ns3); T['FAR48CPFMM']='%.4f'%(fd4[48]['Cpfm'] if 'Cpfm' in fd4[48] else 0.0)

    # ---- raw-excess far tokens
    try:
        R=json.load(open('logs/r1627j_rawfar.json'))
        for n in ('48','51','54'):
            if n in R:
                T['RAW'+n]='%.5f'%R[n]['exc']; T['RAW'+n+'SE']='%.5f'%R[n]['se']
                T['RAW'+n+'G']='%d'%R[n]['G']; T['RAW'+n+'A']='%.4f'%R[n]['A']; T['RAW'+n+'B']='%.4f'%R[n]['B']
                T['RAW'+n+'DA']='%+.1f'%((R[n]['exc']-R[n]['A'])/R[n]['se']); T['RAW'+n+'DB']='%+.1f'%((R[n]['exc']-R[n]['B'])/R[n]['se'])
    except Exception as e:
        print('rawfar missing',e)
    # ---- d3 far point n=40
    try:
        Ns=[]
        for p in glob.glob('logs/r1624a_far40d3*.json'):
            o=json.load(open(p))
            lst=o if isinstance(o,list) else [o]
            for q in lst:
                if isinstance(q,dict) and q.get('pg'): Ns.extend(q['pg']['N'])
        v=np.array(Ns,float); e=float(v.var(ddof=1)/v.mean()**2)
        T['D3FAR40G']='%d'%len(v); T['D3FAR40EXC']='%.5f'%e; T['D3FAR40N40']='%.1f'%v.mean()
    except Exception as e: print('d3 40 missing',e)
    # ---- gamma conclusion by rule
    g=float(T['GAMMA4']); s=float(T['GAMMASE4'])
    if abs(g-0.25)<=0.075 and abs(g) > 3*s:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$ 与 $1/4$ 相容（$|\\hat\\gamma-1/4|=%.3f$），而常数斜率 $\\gamma=0$ 被排除（$%.1f\\sigma$）'%(g,s,abs(g-0.25),abs(g)/s)
    elif abs(g)<=3*s:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$ 与常数斜率 $\\gamma=0$ 相容，$n^{-1/4}$ 被排除'%(g,s)
    else:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$：既非 $\\gamma=0$（差 $%.1f\\sigma$）也偏离 $1/4$ 达 $%.3f$'%(g,s,abs(g)/s,abs(g-0.25))

    # ---- a*n^(1/4), offsets vs far series
    aq=[(-A[k]['a'])*k[1]**0.25 for k in d4]; T['AQ4']='/'.join('%.4f'%v for v in aq)
    T['AQ4WT']='%.4f'%float(np.mean(aq)); T['AQ4SD']='%.4f'%float(np.std(aq,ddof=1))
    T['ARATIO4']='%.3f'%(-A[d4[-1]]['a']/(-A[d4[0]]['a']))
    aq3=[(-A[k]['a'])*k[1]**0.25 for k in d3w]; T['AQ3']='/'.join('%.4f'%v for v in aq3)
    try:
        FD2=json.load(open('logs/r1626f_pfdec.json')); f4={r['n']:r for r in FD2['4']}; f3={r['n']:r for r in FD2['3']}
        off=[]
        for k in d4:
            n=k[1]
            if n in f4: off.append('%+.1f%%'%(100*(A[k]['exc']/f4[n]['e_pf']-1)))
        T['PROBEOFF']='/'.join(off)
        off3=[]
        for k in d3w:
            n=k[1]
            if n in f3: off3.append('%+.1f%%'%(100*(A[k]['exc']/f3[n]['e_pf']-1)))
        T['PROBEOFF3']='/'.join(off3)
        T['FARPFSHARE']='/'.join('%.3f'%(f4[k[1]]['e_pf']/f4[k[1]]['e_raw']) for k in d3w if k[1] in f4) if False else ''
    except Exception as e: print('off calc',e)

    # ---- d3 table restricted to G>=150, weak rows listed separately
    d3w=[k for k in d3 if A[k]['G']>=150]; d3x=[k for k in d3 if A[k]['G']<150]
    T['TABD3']='。'.join(row3(A[k]) for k in d3w); T['NPT3W']='%d'%len(d3w)
    T['NRANG3W']='$n=%d$–$%d$'%(min(k[1] for k in d3w),max(k[1] for k in d3w))
    T['D3WEAK']='；'.join('$n=%d$（$G=%d$）：exc$=%.5f$、a$=%.4f$、T3var$=%.3f$'%(k[1],A[k]['G'],A[k]['exc'],-A[k]['a'],A[k]['t3v']) for k in d3x) or '（无）'
    T['ALIST3']='/'.join('%.5f'%(-A[k]['a']) for k in d3w)
    T['T3VLIST3']='/'.join('%.3f'%A[k]['t3v'] for k in d3w)
    T['T3MLIST3']='/'.join('%.3f'%A[k]['t3m'] for k in d3w)
    T['CORRLIST3']='/'.join('%.3f'%A[k]['corr'] for k in d3w)
    T['SHARELIST3']='/'.join('%.3f'%A[k]['share'] for k in d3w)
    T['CT3LIST3']='/'.join('%.4f'%A[k]['CT3'] for k in d3w)
    T['EXCT3LIST3']='/'.join('%.5f'%A[k]['excT3'] for k in d3w)
    T['T4CORRLIST3']='/'.join('%+.3f'%A[k]['corr_t4'] for k in d3w)
    T['EXTLIST3']='/'.join('%.5f'%A[k]['exc'] for k in d3w)
    T['CPFLIST3']='/'.join('%.4f'%A[k]['Cpf'] for k in d3w)
    T['GEX3']='/'.join('%d'%A[k]['G'] for k in d3w); T['GEX4']='/'.join('%d'%A[k]['G'] for k in d4)
    # gamma ranges
    for tag in ('3','4'):
        g=float(T['GAMMA'+tag]); s=float(T['GAMMASE'+tag])
        T['GAMMARANGE'+tag]='$%.3f$–$%.3f$'%(max(0.0,g-s),g+s)
    # ---- far-series tokens (from logs/r1626f_pfdec.json)
    FD=json.load(open('logs/r1626f_pfdec.json'))
    fd4={r['n']:r for r in FD['4']}; fd3={r['n']:r for r in FD['3']}
    def fwt(rows,key):
        v=[r[key] for r in rows]; w=[1/max(r['se_pf'],1e-9)**2*0+1 for r in rows]
        return float(np.mean(v))
    T['FAR48G']='%d'%fd4[48]['G']; T['FAR48EXC']='%.5f'%fd4[48]['e_pf']; T['FAR48CPF']='%.4f'%fd4[48]['Cpf']
    T['FAR51G']='%d'%fd4[51]['G']; T['FAR51EXC']='%.5f'%fd4[51]['e_pf']; T['FAR51CPF']='%.4f'%fd4[51]['Cpf']
    T['FAR51SE']='%.5f'%fd4[51]['se_pf']; T['FAR51C1']='%.3f'%fd4[51]['C1']; T['FAR51F1']='%.4f'%fd4[51]['F1']
    T['FAR51OWN1']='%+.5f'%fd4[51]['own1']; T['FAR51OWN2']='%+.5f'%fd4[51]['own2']; T['FAR51CR']='%+.5f'%fd4[51]['cr']
    ns4=[n for n in sorted(fd4) if n>=12]; v4=[fd4[n]['Cpf'] for n in ns4]
    T['CPF14']='%.4f'%float(np.mean(v4)); T['CPF14N']='%d'%len(v4)
    low=[fd4[n]['Cpf'] for n in ns4 if n<=39]; hi=[fd4[n]['Cpf'] for n in ns4 if n>=42]
    T['CPFLOW']='%.4f'%float(np.mean(low)); T['CPFHIGH']='%.4f'%float(np.mean(hi))
    T['CPFLOWN']='%d'%len(low); T['CPFHIGHN']='%d'%len(hi)
    ns3=[n for n in sorted(fd3)]; T['D3CPFWT']='%.4f'%float(np.mean([fd3[n]['Cpf'] for n in ns3])); T['D3CPFWTRANGE']='%.4f$–$%.4f'%(min(fd3[n]['Cpf'] for n in ns3),max(fd3[n]['Cpf'] for n in ns3))
    T['D3CPFN']='%d'%len(ns3)
    T['D3NMAX']='%d'%max(ns3); T['FAR48CPFMM']='%.4f'%(fd4[48]['Cpfm'] if 'Cpfm' in fd4[48] else 0.0)

    # ---- raw-excess far tokens
    try:
        R=json.load(open('logs/r1627j_rawfar.json'))
        for n in ('48','51','54'):
            if n in R:
                T['RAW'+n]='%.5f'%R[n]['exc']; T['RAW'+n+'SE']='%.5f'%R[n]['se']
                T['RAW'+n+'G']='%d'%R[n]['G']; T['RAW'+n+'A']='%.4f'%R[n]['A']; T['RAW'+n+'B']='%.4f'%R[n]['B']
                T['RAW'+n+'DA']='%+.1f'%((R[n]['exc']-R[n]['A'])/R[n]['se']); T['RAW'+n+'DB']='%+.1f'%((R[n]['exc']-R[n]['B'])/R[n]['se'])
    except Exception as e:
        print('rawfar missing',e)
    # ---- d3 far point n=40
    try:
        Ns=[]
        for p in glob.glob('logs/r1624a_far40d3*.json'):
            o=json.load(open(p))
            lst=o if isinstance(o,list) else [o]
            for q in lst:
                if isinstance(q,dict) and q.get('pg'): Ns.extend(q['pg']['N'])
        v=np.array(Ns,float); e=float(v.var(ddof=1)/v.mean()**2)
        T['D3FAR40G']='%d'%len(v); T['D3FAR40EXC']='%.5f'%e; T['D3FAR40N40']='%.1f'%v.mean()
    except Exception as e: print('d3 40 missing',e)
    # ---- gamma conclusion by rule
    g=float(T['GAMMA4']); s=float(T['GAMMASE4'])
    if abs(g-0.25)<=0.075 and abs(g) > 3*s:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$ 与 $1/4$ 相容（$|\\hat\\gamma-1/4|=%.3f$），而常数斜率 $\\gamma=0$ 被排除（$%.1f\\sigma$）'%(g,s,abs(g-0.25),abs(g)/s)
    elif abs(g)<=3*s:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$ 与常数斜率 $\\gamma=0$ 相容，$n^{-1/4}$ 被排除'%(g,s)
    else:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$：既非 $\\gamma=0$（差 $%.1f\\sigma$）也偏离 $1/4$ 达 $%.3f$'%(g,s,abs(g)/s,abs(g-0.25))

    # ---- a*n^(1/4), offsets vs far series
    aq=[(-A[k]['a'])*k[1]**0.25 for k in d4]; T['AQ4']='/'.join('%.4f'%v for v in aq)
    T['AQ4WT']='%.4f'%float(np.mean(aq)); T['AQ4SD']='%.4f'%float(np.std(aq,ddof=1))
    T['ARATIO4']='%.3f'%(-A[d4[-1]]['a']/(-A[d4[0]]['a']))
    aq3=[(-A[k]['a'])*k[1]**0.25 for k in d3w]; T['AQ3']='/'.join('%.4f'%v for v in aq3)
    try:
        FD2=json.load(open('logs/r1626f_pfdec.json')); f4={r['n']:r for r in FD2['4']}; f3={r['n']:r for r in FD2['3']}
        off=[]
        for k in d4:
            n=k[1]
            if n in f4: off.append('%+.1f%%'%(100*(A[k]['exc']/f4[n]['e_pf']-1)))
        T['PROBEOFF']='/'.join(off)
        off3=[]
        for k in d3w:
            n=k[1]
            if n in f3: off3.append('%+.1f%%'%(100*(A[k]['exc']/f3[n]['e_pf']-1)))
        T['PROBEOFF3']='/'.join(off3)
        T['FARPFSHARE']='/'.join('%.3f'%(f4[k[1]]['e_pf']/f4[k[1]]['e_raw']) for k in d3w if k[1] in f4) if False else ''
    except Exception as e: print('off calc',e)
    json.dump({'A':{'%d_%d'%k:v for k,v in A.items()},'T':T},open('logs/r1627_tok.json','w'),indent=1)
    for k in sorted(T): print('%-12s %s'%(k,T[k]))
main()

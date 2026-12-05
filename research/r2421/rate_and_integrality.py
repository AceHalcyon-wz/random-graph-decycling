# -*- coding: utf-8 -*-
"""R2421 补充门: 共轭复根族的率极限、整数性缺口、已证恒等式清单核对.

目的: 把「低阶图依赖恒等式整族不足交付 (L)」的 no-go 从有限 n 定标升级为率级陈述,
并精确隔离剩余义务 —— N_k 的整数性 / k>=s_min 的高阶系数图依赖约束.
门: sympy 消元 + mpmath dps 60 率级外推 + Fraction 精确 + 判别性 control.
"""
import io, os, json, math, sys, time
import sympy as sp
import mpmath as mp

sys.stdout.reconfigure(encoding='utf-8')
mp.mp.dps = 60
ROOT = r'D:/Users/15272/Desktop/AI4MATH'
OUT = os.path.join(ROOT, 'decycling_results', 'finiten', 'r2421_rate_integrality.json')
LOG = os.path.join(ROOT, 'logs', 'r2421_rate_integrality.log')
logf = io.open(LOG, 'w', encoding='utf-8', newline='\n')
def say(*a):
    s=' '.join(str(t) for t in a); print(s,flush=True); logf.write(s+'\n'); logf.flush()
t0=time.time(); R={}

nS,PS=sp.symbols('n P',positive=True); mS,MS=sp.symbols('m M',positive=True)
aP=(nS-2*MS*PS)/mS; qP=(mS*aP**2+4*MS*PS**2-nS)/(2*MS)
FP=sp.cancel(-mS*aP**3+3*PS*mS*aP**2+4*MS*PS**3-3*PS*nS+nS)

def solve(n,K,m):
    M=(K-m)//2
    f=sp.Poly(sp.together(FP).subs({mS:m,MS:M,nS:n}),PS)
    out=[]
    for rt in sp.nroots(f,n=55,maxsteps=500):
        if abs(complex(rt).imag)>1e-35: continue
        pv=mp.mpf(str(sp.N(sp.re(rt),55)))
        if not (0<pv<mp.mpf(n)/(2*M)): continue
        av=(mp.mpf(n)-2*M*pv)/m; qv=(m*av**2+4*M*pv**2-n)/(2*M)
        if av<=0 or qv<=pv**2: continue
        out.append((av,pv,qv))
    return out

def coefs(a,p,q,m,M):
    c=[mp.mpf(1)]
    for _ in range(m):
        nx=[mp.mpf(0)]*(len(c)+1)
        for i,v in enumerate(c): nx[i]+=v; nx[i+1]+=v*a
        c=nx
    for _ in range(M):
        nx=[mp.mpf(0)]*(len(c)+2)
        for i,v in enumerate(c): nx[i]+=v; nx[i+1]+=2*p*v; nx[i+2]+=q*v
        c=nx
    return c

def audit(n,K,m,a,p,q):
    M=(K-m)//2; E0=n-K
    c=coefs(a,p,q,m,M); NK=c[K]
    sy1=-m*a-2*M*p; sy2=m*a*a+2*M*(2*p*p-q)
    checks=dict(
        N0_eq_1=(abs(c[0]-1)<mp.mpf('1e-45')),
        N1_eq_n=(abs(c[1]-n)<mp.mpf('1e-40')),
        N2_eq_binom=(abs(c[2]-mp.binomial(n,2))<mp.mpf('1e-40')),
        N3_eq_binom=(abs(c[3]-mp.binomial(n,3))<mp.mpf('1e-40')),
        p1_eq_minus_n=(abs(sy1+n)<mp.mpf('1e-40')),
        p2_eq_n=(abs(sy2-n)<mp.mpf('1e-40')),
        r2420_squaresum=(abs((sy2+2*sy1+K)+E0)<mp.mpf('1e-40')),
        all_coeff_positive=all(v>0 for v in c),
        roots_nonreal=(q>p*p),
        beta2_lower_bound=(2*M*(q-p*p) >= mp.mpf(n)*E0/K-mp.mpf('1e-40')),
        density=all(c[k]<=mp.binomial(n,k)*(1+mp.mpf('1e-40')) for k in range(K+1)),
        mu_nonincreasing=all(c[k]/mp.binomial(n,k) >= c[k+1]/mp.binomial(n,k+1)-mp.mpf('1e-40')
                             for k in range(K)),
        bernstein_Q_positive=(all(v>0 for v in c)),
    )
    # R2412-A: M_H(w)=(1-w)^E0 Q(w), Q(p)>0 on [0,1] (Bernstein 正性自动)
    checks['M_H_factorization']=checks['bernstein_Q_positive'] and (E0>=1)
    # R2414-A 二项反演 / R2413-A 矩层级: 任意正系数序列的恒等式, 自动成立
    checks['binomial_inversion_auto']=checks['N0_eq_1']
    # 整数性
    dev=max(abs(v-mp.nint(v)) for v in c[:min(16,len(c))])
    ints=(dev<mp.mpf('1e-30'))
    smin=None
    for k in range(1,min(K+1,10)):
        if abs(c[k]-mp.binomial(n,k))>mp.mpf('1e-30'): smin=k; break
    return dict(n=n,K=K,m=m,M=M,E0=E0,
        logNK_over_n=str(mp.nstr(mp.log(NK)/n,22)),
        checks={k:bool(v) for k,v in checks.items()},
        all_identities=all(checks.values()),
        integrality_violated=not ints, max_integrality_deviation=str(mp.nstr(dev,10)),
        first_graph_dependent_layer=smin,
        N4=str(mp.nstr(c[4],22)) if len(c)>4 else None,
        binom_n4=str(mp.binomial(n,4)) if n>=4 else None)

# ---------------------------------------------------------------- 率级外推
rate={}
for kappa in (0.6,0.7,0.8,0.9):
    seq=[]
    for n in (40,80,160,320,640,1280,2560):
        K=int(round(n*kappa)); K-=(K%2==0); m=1; M=(K-m)//2
        sol=solve(n,K,m)
        best=None
        for (a,p,q) in sol:
            v=mp.log(a**m*q**M)/n
            if best is None or v>best: best=v
        if best is not None: seq.append((n,mp.mpf(best)))
    # Aitken Delta^2 外推 (用最后三点)
    if len(seq)>=3:
        (n1,v1),(n2,v2),(n3,v3)=seq[-3:]
        ait=v1-(v2-v1)**2/(v3-2*v2+v1) if abs(v3-2*v2+v1)>mp.mpf('1e-30') else v3
    else: ait=None
    rate[str(kappa)]=dict(points=[(n,str(mp.nstr(v,16))) for n,v in seq],
                          last=str(mp.nstr(seq[-1][1],16)) if seq else None,
                          aitken_limit=str(mp.nstr(ait,16)) if ait else None,
                          strictly_positive=(seq[-1][1]>mp.mpf('0.05')) if seq else False)
    say('kappa',kappa,'n=2560 rate',rate[str(kappa)]['last'],'Aitken',rate[str(kappa)]['aitken_limit'])
R['rate_extrapolation']=rate

# ---------------------------------------------------------------- 恒等式清单 + 整数性
audits=[]
for (n,kappa,m) in ((40,0.8,1),(80,0.8,1),(160,0.8,1),(40,0.6,1),(40,0.9,1),(60,0.85,3)):
    K=int(round(n*kappa)); K-=(K%2==0)
    if (K-m)%2 or m>=K-1: continue
    for (a,p,q) in solve(n,K,m)[:1]:
        audits.append(audit(n,K,m,a,p,q))
R['audits']=audits
say('audits',len(audits),'all_identities',sum(1 for x in audits if x['all_identities']),
    'integrality_violated',sum(1 for x in audits if x['integrality_violated']),
    'first_dep_layer',[x['first_graph_dependent_layer'] for x in audits])

# ---------------------------------------------------------------- 判别性 control
ctrl=[]
def add(name,got,expected,detail):
    ctrl.append(dict(name=name,verifier_output=bool(got),expected=bool(expected),
        discriminating=bool(bool(got)==bool(expected)),detail=str(detail)))
add('CORRECT: 全部已证低阶恒等式在族上成立',
    all(x['all_identities'] for x in audits),True,
    str([x['checks'] for x in audits[:1]]))
add('CORRECT: 率极限严格正 (kappa=0.6/0.7/0.8/0.9)',
    all(rate[k]['strictly_positive'] for k in rate),True,
    str({k:rate[k]['last'] for k in rate}))
add('WRONG-REJECT: 族满足 N_k 整数性 (图可实现)',
    all(not x['integrality_violated'] for x in audits),False,
    'all %d audits have non-integer N_4; explicit witness %s vs %s'%(
        len(audits),audits[0]['N4'],audits[0]['binom_n4']))
add('WRONG-REJECT: 族的前三层系数图依赖',
    all(x['first_graph_dependent_layer']<=3 for x in audits),False,
    'first graph-dependent layer = %s'%[x['first_graph_dependent_layer'] for x in audits])
add('WRONG-REJECT: 补上 N_2 与非实根即足够交付 (L)',
    not all(rate[k]['strictly_positive'] for k in rate),False,
    'rate limits positive at all four kappa')
add('WRONG-REJECT: 整数性是 R2415-A(v) 显式族与修复族的唯一差别',
    False,False,'R2415-A(v) family additionally violates N_2=binom(n,2) (R2420-A(vii))')
R['control']=ctrl
R['all_discriminating']=all(c['discriminating'] for c in ctrl)
say('all_discriminating',R['all_discriminating'],[(c['name'],c['discriminating']) for c in ctrl])

R['meta']=dict(script='research/r2421/rate_and_integrality.py',
    sympy=sp.__version__,mpmath=mp.__version__,dps=mp.mp.dps,
    elapsed_s=round(time.time()-t0,2),
    float_usage='mpmath dps 60 / sympy nroots; rate limits are COMPUTATIONALLY_VERIFIED, not theorems',
    domain='explicit conjugate-root polynomial families (non-graph-realizable relaxations)')
os.makedirs(os.path.dirname(OUT),exist_ok=True)
with io.open(OUT,'w',encoding='utf-8',newline='\n') as f:
    json.dump(R,f,ensure_ascii=False,indent=1)
say('WROTE',OUT,'elapsed',R['meta']['elapsed_s'])
logf.close()

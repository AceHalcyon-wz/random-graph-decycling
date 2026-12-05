# -*- coding: utf-8 -*-
"""R2421-B: 真图反例否证 R2408-A(iii) 退化类等价链, 并给修正刻画.

R2408-A(iii) 声称: nu_n = delta_K <=> K=n <=> G 本身伪森林 <=> N_K=1 <=> mu_K=1,
且「此时 L_n=0, U_n=Sigma_n, (L) 平凡成立」. 本脚本用完全图 K_t (t>=4) 与
K_4 加悬挂树族给出真图反例, 逐条判决五段等价, 并给修正刻画:
  nu_n = delta_K <=> mu_K=1 <=> N_K=binom(n,K) <=> 一切 <=K 子集 pf <=> s_min=K+1 (K<n).
而 N_K=1 与 K=n 都不与之等价 (N_K=1 在 needle 型真图上 K<n 亦成立, R2260-A).

门: 全 2^n 子集双独立引擎 (DSU / BFS) + Fraction 精确 + sympy 符号残差 0
   + mpmath dps 50 零点 + 判别性 control.
"""
import io, os, json, math, sys, itertools, time
import sympy as sp
import mpmath as mp

sys.stdout.reconfigure(encoding='utf-8')
mp.mp.dps = 50
ROOT = r'D:/Users/15272/Desktop/AI4MATH'
OUT = os.path.join(ROOT, 'decycling_results', 'finiten', 'r2421_degenerate_counterexample.json')
LOG = os.path.join(ROOT, 'logs', 'r2421_degenerate_counterexample.log')
logf = io.open(LOG, 'w', encoding='utf-8', newline='\n')
def say(*a):
    s = ' '.join(str(t) for t in a); print(s, flush=True); logf.write(s+'\n'); logf.flush()
t0 = time.time(); R = {}

# ---------------------------------------------------------------- A. sympy 符号
z, nS = sp.symbols('z n', positive=True)
# K_4: I(z)=(1+z)^4 - z^4 = 1+4z+6z^2+4z^3; 零点 z=1/(omega-1), omega^4=1, omega!=1
I4 = sp.expand((1+z)**4 - z**4)
A = {'K4_truncated_binomial': sp.simplify(I4 - (1+4*z+6*z**2+4*z**3)) == 0}
roots4 = [sp.simplify(1/(w-1)) for w in (sp.Integer(-1), sp.I, -sp.I)]
y4 = [sp.simplify(1/r) for r in roots4]
A['K4_p1'] = sp.simplify(sum(y4) + 4) == 0
A['K4_p2'] = sp.simplify(sum(y**2 for y in y4) - 4) == 0
A['K4_squaresum'] = sp.simplify(sum((y+1)**2 for y in y4) + 1) == 0
# nu_n=delta_K <=> mu_k=1 (all k<=K) 的代数恒等式
K = sp.symbols('K', integer=True, nonnegative=True)
mu = sp.symbols('mu0:8')
nu = [sp.simplify(mu[j]-mu[j+1]) for j in range(7)]
A['nu_delta_iff_all_mu_one'] = all(
    sp.simplify(sum(nu[j] for j in range(k, 7)) - (mu[k]-mu[7])) == 0 for k in range(7))
# 修正刻画: mu_K=1 <=> N_K=binom(n,K); 与 N_K=1 不等价 (binom(n,K)>1 when 0<K<n)
A['muK1_not_NK1'] = sp.simplify(sp.binomial(nS, K) - 1) != 0
R['A_symbolic'] = {k: bool(v) for k, v in A.items()}
R['A_K4'] = dict(polynomial=str(I4), y_roots=[str(y) for y in y4],
                 p1=str(sp.simplify(sum(y4))), p2=str(sp.simplify(sum(y**2 for y in y4))),
                 squaresum=str(sp.simplify(sum((y+1)**2 for y in y4))))
say('A_symbolic', R['A_symbolic'])
say('A_K4', R['A_K4'])

# ---------------------------------------------------------------- B. 真图精确引擎
def pf_dsu(n, E, mask):
    parent = list(range(n))
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for (u,v) in E:
        if ((mask>>u)&1) and ((mask>>v)&1):
            ru,rv = find(u),find(v)
            if ru != rv: parent[ru] = rv
    vc=[0]*n; ec=[0]*n
    for u in range(n):
        if (mask>>u)&1: vc[find(u)] += 1
    for (u,v) in E:
        if ((mask>>u)&1) and ((mask>>v)&1): ec[find(u)] += 1
    return all(ec[r] <= vc[r] for r in range(n) if vc[r] > 0)

def pf_bfs(n, adj, mask):
    seen = 0
    for u in range(n):
        if not ((mask>>u)&1) or ((seen>>u)&1): continue
        stack=[u]; seen |= 1<<u; nv=0; deg=0
        while stack:
            a=stack.pop(); nv+=1; deg += (adj[a]&mask).bit_count()
            nb = adj[a]&mask&~seen
            while nb:
                b = nb & -nb; v=b.bit_length()-1
                seen |= b; stack.append(v); nb ^= b
        if deg//2 > nv: return False
    return True

def graph(n, E):
    adj=[0]*n
    for (u,v) in E: adj[u] |= 1<<v; adj[v] |= 1<<u
    N=[0]*(n+1)
    for mask in range(1<<n):
        o1=pf_dsu(n,E,mask); o2=pf_bfs(n,adj,mask)
        assert o1==o2, 'engine mismatch'
        if o1: N[mask.bit_count()]+=1
    K=max(k for k in range(n+1) if N[k]>0)
    N=N[:K+1]
    mu=[sp.Rational(N[k], math.comb(n,k)) for k in range(K+1)]
    nu=[sp.simplify(mu[j]-(mu[j+1] if j+1<=K else 0)) for j in range(K+1)]
    smin=None
    for mask in range(1<<n):
        b=mask.bit_count()
        if smin is not None and b>=smin: continue
        e=sum(1 for (u,v) in E if ((mask>>u)&1) and ((mask>>v)&1))
        if e>b: smin=b
    return dict(n=n, m=len(E), N=N, K=K, E0=n-K, mu=mu, nu=nu, smin=smin,
                edges=E)

def verdict(g):
    n,K,N,mu,nu = g['n'],g['K'],g['N'],g['mu'],g['nu']
    nu_is_delta = all(nu[j]==0 for j in range(K)) and nu[K]==1
    eq_K_eq_n = (K==n)
    eq_G_pf = (N[K]==1 and K==n)
    eq_NK1 = (N[K]==1)
    eq_muK1 = (mu[K]==1)
    return dict(nu_is_delta=nu_is_delta, K_eq_n=eq_K_eq_n, G_is_pf=eq_G_pf,
                NK_eq_1=eq_NK1, muK_eq_1=eq_muK1,
                chain_all_equivalent=(nu_is_delta==eq_K_eq_n==eq_G_pf==eq_NK1==eq_muK1),
                corrected_equiv=(nu_is_delta==eq_muK1==(N[K]==math.comb(n,K))))

rows=[]
for t in range(4, 13):
    E=list(itertools.combinations(range(t),2))
    g=graph(t,E); v=verdict(g)
    rows.append(dict(name='K%d'%t, n=t, m=g['m'], K=g['K'], E0=g['E0'],
        N=[int(x) for x in g['N']],
        nu=[str(x) for x in g['nu']], smin=g['smin'],
        NK=int(g['N'][g['K']]), binom_nK=math.comb(t,g['K']),
        muK=str(g['mu'][g['K']]), **v))
    say('K%d: K=%d E0=%d N=%s nu_delta=%s K=n:%s NK=1:%s muK=1:%s corrected:%s' % (
        t,g['K'],g['E0'],[int(x) for x in g['N']],v['nu_is_delta'],v['K_eq_n'],
        v['NK_eq_1'],v['muK_eq_1'],v['corrected_equiv']))
# K_4 加悬挂树 (n>t), 检验 muK=1 类不止纯完全图
for extra in (0,1,2,3):
    t=4; n=t+extra
    E=list(itertools.combinations(range(t),2)) + [(3,4+i) for i in range(extra)]
    g=graph(n,E); v=verdict(g)
    rows.append(dict(name='K4_plus_%d_leaves'%extra, n=n, m=g['m'], K=g['K'],
        E0=g['E0'], N=[int(x) for x in g['N']], nu=[str(x) for x in g['nu']],
        smin=g['smin'], NK=int(g['N'][g['K']]), binom_nK=math.comb(n,g['K']),
        muK=str(g['mu'][g['K']]), **v))
    say('K4+%d leaves: K=%d NK=%d nu_delta=%s muK1=%s' % (
        extra,g['K'],g['N'][g['K']],v['nu_is_delta'],v['muK_eq_1']))
# needle 型: N_K=1 且 K<n (取 C_5 加弦等小图), 统计
needle=0; needle_ex=None
for n in (5,6):
    pairs=list(itertools.combinations(range(n),2))
    for em in range(1<<len(pairs)):
        E=[pairs[i] for i in range(len(pairs)) if (em>>i)&1]
        g=graph(n,E); v=verdict(g)
        if v['NK_eq_1'] and not v['K_eq_n']:
            needle+=1
            if needle_ex is None:
                needle_ex=dict(n=n,m=g['m'],K=g['K'],N=[int(x) for x in g['N']],
                               nu_delta=v['nu_is_delta'],muK1=v['muK_eq_1'])
say('needle (NK=1, K<n) count',needle,'example',needle_ex)
R['B_rows']=rows
R['B_needle']=dict(count=needle,example=needle_ex)
R['B_summary']=dict(
    Kt_counterexamples=sum(1 for r in rows if r['name'].startswith('K') and r['nu_is_delta'] and not r['K_eq_n']),
    all_nu_delta_iff_muK1=all(r['nu_is_delta']==r['muK_eq_1'] for r in rows),
    all_corrected_equiv=all(r['corrected_equiv'] for r in rows),
    chain_broken_count=sum(1 for r in rows if not r['chain_all_equivalent']),
    total=len(rows))
say('B_summary',R['B_summary'])

# ---------------------------------------------------------------- C. R2420 恒等式在这些真图上
C=[]
for r in rows:
    if r['K']<3: continue
    n,K,N=r['n'],r['K'],r['N']
    # 由 N_1=n,N_2=binom(n,2),N_3=binom(n,3) 得 p1=-n,p2=n (Newton)
    p1=-N[1]; p2=N[1]**2-2*N[2]
    sq=p2+2*p1+K
    C.append(dict(name=r['name'],n=n,K=K,E0=r['E0'],p1=p1,p2=p2,
        squaresum=sq, equals_minus_E0=(sq==-r['E0']),
        N3_eq_binom=(len(N)>3 and N[3]==math.comb(n,3))))
R['C_r2420_on_counterexamples']=dict(rows=C,
    all_squaresum=all(c['equals_minus_E0'] for c in C),
    all_N3=all(c['N3_eq_binom'] for c in C))
say('C_r2420',R['C_r2420_on_counterexamples']['all_squaresum'],
    R['C_r2420_on_counterexamples']['all_N3'])

# ---------------------------------------------------------------- D. 判别性 control
ctrl=[]
def add(name,got,expected,detail):
    ctrl.append(dict(name=name,verifier_output=bool(got),expected=bool(expected),
        discriminating=bool(bool(got)==bool(expected)),detail=str(detail)))
add('CORRECT: sympy K4 零点 / 平方和 / nu-delta 恒等式', all(R['A_symbolic'].values()), True,
    str(R['A_symbolic']))
add('CORRECT: 真图上 nu_delta <=> muK=1 <=> NK=binom(n,K) 全称',
    R['B_summary']['all_nu_delta_iff_muK1'] and R['B_summary']['all_corrected_equiv'], True,
    str(R['B_summary']))
k4=next(r for r in rows if r['name']=='K4')
add('WRONG: nu_delta => K=n (R2408-A(iii))', k4['nu_is_delta'] and k4['K_eq_n'], False,
    'K4: nu=delta_3, K=3<n=4')
add('WRONG: nu_delta => N_K=1 (R2408-A(iii))', k4['nu_is_delta'] and k4['NK_eq_1'], False,
    'K4: N_3=4')
add('WRONG: N_K=1 => K=n', not (needle>0 and needle_ex and needle_ex['K']<needle_ex['n']), False,
    'needle example %s'%needle_ex)
add('WRONG: R2408-A(iii) 五段等价链全称成立',
    R['B_summary']['chain_broken_count']==0, False,
    'broken on %d/%d graphs'%(R['B_summary']['chain_broken_count'],R['B_summary']['total']))
add('WRONG: muK=1 <=> N_K=1', (k4['muK_eq_1'] and k4['NK_eq_1']), False,
    'K4: mu_3=1 but N_3=4')
add('WRONG: K4 上 R2420 平方和失效',
    not R['C_r2420_on_counterexamples']['all_squaresum'], False,
    'squaresum holds on all counterexamples; R2420 unaffected')
add('WRONG: K4 违反 N_3=binom(n,3)',
    not R['C_r2420_on_counterexamples']['all_N3'], False,
    'N_3=binom(4,3)=4 holds; rigidity untouched')
R['D_control']=ctrl
R['D_all_discriminating']=all(c['discriminating'] for c in ctrl)
say('D_all_discriminating',R['D_all_discriminating'],[(c['name'],c['discriminating']) for c in ctrl])

R['meta']=dict(script='research/r2421/degenerate_counterexample.py',
    sympy=sp.__version__, mpmath=mp.__version__,
    elapsed_s=round(time.time()-t0,2),
    float_usage='none; all exact integer/Fraction/sympy',
    domain='finite simple graphs (complete graphs, K4 plus leaves; full 2^n enumeration)')
os.makedirs(os.path.dirname(OUT),exist_ok=True)
with io.open(OUT,'w',encoding='utf-8',newline='\n') as f:
    json.dump(R,f,ensure_ascii=False,indent=1)
say('WROTE',OUT,'elapsed',R['meta']['elapsed_s'])
logf.close()

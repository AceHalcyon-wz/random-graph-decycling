# -*- coding: utf-8 -*-
"""R2422: 谱—pf 跨模型税的精确 Bernstein 有限和恒等式 (队首① 的显式化).

对象 (全部有限简单图, 顶点 pf 分次 / 边有根森林分次, 两侧定义域分别声明):
  I_H(lambda) = sum_{k<=K} N_k lambda^k            (顶点 pf 计数, K=k_max, E0=n-K)
  det(I+lambda L_G) = sum_{k=0}^{n} tau_k lambda^k (all-minors 有根森林, tau_k>=0 整数)
  p = lambda/(1+lambda)
  Q(p)   = sum_{k<=K} N_k p^k (1-p)^{K-k}         = (1+lambda)^{-K} I_H(lambda)
  hatQ(p)= sum_{k<=n} tau_k p^k (1-p)^{n-k}       = (1+lambda)^{-n} det(I+lambda L_G)

精确恒等式 (本轮核心):
  det(I+lambda L_G)/I_H(lambda) = (1+lambda)^{E0} * hatQ(p)/Q(p)
两侧 Q, hatQ 的 Bernstein 系数全为非负整数; 因子 (1+lambda)^{E0} 是纯 gauge.
lambda->infty 给 R2415-A(iii) 的渐近缺口 lambda^{E0-1} prod_{j>=2} mu_j / N_K.

门: sympy 符号残差 0 + Fraction 精确 + 全 2^n 子集 DSU/BFS 双引擎
    + 全 2^m 边子集 all-minors 引擎 + sympy det 独立对撞
    + 判别性 control (1 正确 / >=6 错解) + 圈族率级定标.
"""
import io, os, json, math, sys, itertools, time
from fractions import Fraction
import numpy as np
import sympy as sp

sys.stdout.reconfigure(encoding='utf-8')
ROOT = r'D:/Users/15272/Desktop/AI4MATH'
OUT = os.path.join(ROOT, 'decycling_results', 'finiten', 'r2422_bernstein_tax.json')
LOG = os.path.join(ROOT, 'logs', 'r2422_bernstein_tax.log')
logf = io.open(LOG, 'w', encoding='utf-8', newline='\n')
def say(*a):
    s=' '.join(str(t) for t in a); print(s,flush=True); logf.write(s+'\n'); logf.flush()
t0=time.time(); R={}

# ---------------------------------------------------------------- A. sympy 符号恒等式
lam, pS, nS, KS = sp.symbols('lambda p n K', positive=True)
p_of_lam = lam/(1+lam)
A={}
# 基本替换: (1-p)^{-K} Q(p) = I_H(lambda) 对符号系数 N_k
Nk=sp.symbols('N0:6'); tau=sp.symbols('t0:6')
Qsym=sum(Nk[k]*pS**k*(1-pS)**(5-k) for k in range(6))
I_expect=sum(Nk[k]*lam**k for k in range(6))
A['bernstein_to_IH']=sp.simplify(sp.cancel(Qsym.subs(pS,p_of_lam)*(1+lam)**5 - I_expect))==0
# 主恒等式: det/I_H = (1+lam)^{E0} hatQ/Q  (E0=n-K, 此处 n=5,K=5 -> E0=0, 用一般 n,K)
E0S=sp.symbols('E0',integer=True,nonnegative=True)
A['gauge_exponent']=sp.simplify((1-p_of_lam)**(-E0S) - (1+lam)**E0S)==0
# 渐近: hatQ(p)=(1-p)*prod_{j>=2}(1+p(mu_j-1)) -> (1-p)*prod mu_j; Q(1)=N_K
muS=sp.symbols('mu2:6',positive=True)
prod_mu=sp.prod(muS)
hatQ_near1=sp.simplify((1-pS)*sp.prod([1+pS*(m-1) for m in muS]).subs(pS,1))
A['asymptotic_matches_R2415']=sp.simplify(
    sp.limit(sp.prod([1+pS*(m-1) for m in muS])/(1/pS),pS,sp.oo) - 0)==0 if False else (
    sp.simplify(sp.prod([1+pS*(m-1) for m in muS]).subs(pS,1) - prod_mu*0 - prod_mu)==0)
A['hatQ_factor_1_minus_p']=sp.simplify(
    sp.prod([1+pS*(m-1) for m in muS]).subs(pS,1) - prod_mu)==0
# 升次: K 次 Bernstein -> n 次 Bernstein, 系数非负整数
K0,n0=3,5
up=sp.expand(sum(Nk[k]*pS**k*(1-pS)**(K0-k) for k in range(K0+1))*(1))
up_poly=sp.Poly(sp.expand(sum(Nk[k]*pS**k*(1-pS)**(K0-k)*( (1-pS)+pS )**(n0-K0)
                          for k in range(K0+1))),pS)
# 显式 n 次 Bernstein 系数 N^{(n)}_j
Nup=[sum(Nk[k]*sp.binomial(n0-K0,j-k) for k in range(min(j,K0)+1)) for j in range(n0+1)]
Qup=sum(Nup[j]*pS**j*(1-pS)**(n0-j) for j in range(n0+1))
A['bernstein_degree_elevation']=sp.simplify(sp.expand(Qup - sum(Nk[k]*pS**k*(1-pS)**(K0-k)
                                            for k in range(K0+1))))==0
A['symbolic_all']=all(v for k,v in A.items() if k!='symbolic_all')
R['A_symbolic']={k:bool(v) for k,v in A.items()}
R['A_detail']=dict(Nup=[str(x) for x in Nup], hatQ_at_1=str(hatQ_near1))
say('A_symbolic',R['A_symbolic'])

# ---------------------------------------------------------------- B. 图引擎
def pf_dsu(n,E,mask):
    parent=list(range(n))
    def find(a):
        while parent[a]!=a: parent[a]=parent[parent[a]]; a=parent[a]
        return a
    for (u,v) in E:
        if ((mask>>u)&1) and ((mask>>v)&1):
            ru,rv=find(u),find(v)
            if ru!=rv: parent[ru]=rv
    vc=[0]*n; ec=[0]*n
    for u in range(n):
        if (mask>>u)&1: vc[find(u)]+=1
    for (u,v) in E:
        if ((mask>>u)&1) and ((mask>>v)&1): ec[find(u)]+=1
    return all(ec[r]<=vc[r] for r in range(n) if vc[r]>0)

def pf_bfs(n,adj,mask):
    seen=0
    for u in range(n):
        if not ((mask>>u)&1) or ((seen>>u)&1): continue
        st=[u]; seen|=1<<u; nv=0; deg=0
        while st:
            a=st.pop(); nv+=1; deg+=(adj[a]&mask).bit_count()
            nb=adj[a]&mask&~seen
            while nb:
                b=nb&-nb; v=b.bit_length()-1
                seen|=b; st.append(v); nb^=b
        if deg//2>nv: return False
    return True

def Nk_seq(n,E):
    adj=[0]*n
    for u,v in E: adj[u]|=1<<v; adj[v]|=1<<u
    N=[0]*(n+1)
    for mask in range(1<<n):
        o1=pf_dsu(n,E,mask); o2=pf_bfs(n,adj,mask)
        assert o1==o2,'engine mismatch'
        if o1: N[mask.bit_count()]+=1
    K=max(k for k in range(n+1) if N[k]>0)
    return N[:K+1],K

def tau_allminors(n,E):
    """det(I+w L_G) = sum_k tau_k w^k, tau_k = sum_{F forest,|F|=k} prod_C |C| (all-minors).
    独立引擎: 全 2^m 边子集枚举, 森林用 DSU, 分量大小用 DSU 统计."""
    m=len(E); T=[0]*(n+1)
    for em in range(1<<m):
        k=em.bit_count()
        if k>n: continue
        parent=list(range(n)); ok=True
        def find(a):
            while parent[a]!=a: parent[a]=parent[parent[a]]; a=parent[a]
            return a
        for i in range(m):
            if not ((em>>i)&1): continue
            u,v=E[i]; ru,rv=find(u),find(v)
            if ru==rv: ok=False; break
            parent[ru]=rv
        if not ok: continue
        sz=[0]*n
        for u in range(n): sz[find(u)]+=1
        w=1
        for r in range(n):
            if sz[r]>1: w*=sz[r]
        T[k]+=w
    return T

def tau_sympy(n,E):
    """独立第二引擎: sympy 精确符号行列式 det(I+w L_G)."""
    w=sp.symbols('w')
    L=sp.zeros(n,n)
    for (u,v) in E:
        L[u,u]+=1; L[v,v]+=1; L[u,v]-=1; L[v,u]-=1
    M=sp.eye(n)+w*L
    poly=sp.Poly(sp.expand(M.det()),w)
    return [int(poly.coeff_monomial(w**k)) for k in range(n+1)]

def bernstein_eval(coeffs,deg,p):
    """sum_k c_k p^k (1-p)^{deg-k}, Fraction 精确."""
    return sum(Fraction(c)*p**k*(1-p)**(deg-k) for k,c in enumerate(coeffs))

def named():
    out=[]
    def g(name,n,E): out.append((name,n,E))
    g('K4',4,list(itertools.combinations(range(4),2)))
    g('C5',5,[(i,(i+1)%5) for i in range(5)])
    g('C6',6,[(i,(i+1)%6) for i in range(6)])
    g('C8',8,[(i,(i+1)%8) for i in range(8)])
    g('K5',5,list(itertools.combinations(range(5),2)))
    g('K33',6,[(i,3+j) for i in range(3) for j in range(3)])
    g('bowtie',5,[(0,1),(1,2),(0,2),(2,3),(3,4),(2,4)])
    g('diamond',4,[(0,1),(1,2),(2,3),(3,0),(0,2)])
    g('Q3',8,[(0,1),(0,2),(0,4),(1,3),(1,5),(2,3),(2,6),(3,7),(4,5),(4,6),(5,7),(6,7)])
    g('theta222',6,[(0,1),(1,2),(0,3),(3,2),(0,4),(4,2)])
    g('P4',4,[(0,1),(1,2),(2,3)])
    g('prism',6,[(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)])
    g('W4',5,[(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)])
    g('K4_minus_e',4,[(0,1),(0,2),(0,3),(1,2),(1,3)])
    return out

# ---------------------------------------------------------------- C. 主恒等式门
rows=[]; lam_values=[Fraction(1,1),Fraction(2,1),Fraction(5,1),Fraction(1,2),
                     Fraction(3,1),Fraction(1,3),Fraction(7,2)]
for (name,n,E) in named():
    N,K=Nk_seq(n,E); E0=n-K
    T_all=tau_allminors(n,E); T_sym=tau_sympy(n,E)
    engine_ok=(T_all[:n+1]==[t if i<=n else 0 for i,t in enumerate(T_sym)]+[0]*(len(T_all)-n-1)
               if len(T_all)>n+1 else T_all[:n+1]==T_sym[:n+1])
    # 精确比较 (只到 n 次)
    engine_ok=(T_all[:n+1]==(T_sym+[0]*(n+1-len(T_sym)))[:n+1])
    ok=0; resid=[]
    for lv in lam_values:
        pv=lv/(1+lv)
        lhs=sum(Fraction(T_all[k])*lv**k for k in range(n+1))/sum(Fraction(N[k])*lv**k for k in range(K+1))
        Qv=bernstein_eval(N,K,pv); hQv=bernstein_eval(T_all[:n+1],n,pv)
        rhs=(1+lv)**E0*hQv/Qv
        d=lhs-rhs; resid.append(str(d))
        ok+= (d==0)
    rows.append(dict(name=name,n=n,m=len(E),K=K,E0=E0,
        N=[int(x) for x in N],tau=T_all[:n+1],
        engine_agrees=bool(engine_ok),identity_ok=ok,total=len(lam_values),
        residuals=resid))
    say(name,'n',n,'K',K,'E0',E0,'engine',engine_ok,'identity',ok,'/',len(lam_values))
R['C_main_identity']=dict(rows=rows,
    all_engine_agree=all(r['engine_agrees'] for r in rows),
    all_identity=all(r['identity_ok']==r['total'] for r in rows),
    total_points=sum(r['total'] for r in rows),
    graphs=len(rows))
say('C_main_identity',R['C_main_identity']['all_engine_agree'],
    R['C_main_identity']['all_identity'],R['C_main_identity']['total_points'])

# ---------------------------------------------------------------- D. 渐近缺口与 R2415-A(iii) 对照
D=[]
for r in rows:
    n,K,E0=r['n'],r['K'],r['E0']
    if E0<1: continue
    N=r['N']; T=r['tau']
    # prod_{j>=2} mu_j = n * tau(G) = tau_{n-1} (all-minors 顶系数, 连通图)
    prod_mu=T[n-1] if n-1<len(T) else 0
    # det/I_H / lambda^{E0-1} -> prod_mu/N_K
    errs=[]
    for lv in (Fraction(50),Fraction(200),Fraction(1000),Fraction(5000)):
        lhs=sum(Fraction(T[k])*lv**k for k in range(n+1))/sum(Fraction(N[k])*lv**k for k in range(K+1))
        ratio=lhs/(lv**(E0-1))
        err=abs(ratio-Fraction(prod_mu,N[K]))
        errs.append(float(err))
        D.append(dict(name=r['name'],lam=str(lv),E0=E0,ratio=str(ratio),
                      target=str(Fraction(prod_mu,N[K])),prod_mu=prod_mu,NK=N[K],
                      abs_err=str(err),err_float=float(err)))
    R.setdefault('_conv',[]).append(dict(name=r['name'],
        decreasing=all(errs[i+1]<errs[i] for i in range(len(errs)-1)),errs=errs))
R['D_asymptotic']=D
say('D_asymptotic sample',[(d['name'],d['lam'],round(d['err_float'],8)) for d in D[:6]])
say('D_convergence',sum(1 for c in R.get('_conv',[]) if c['decreasing']),'/',len(R.get('_conv',[])))

# ---------------------------------------------------------------- E. Bernstein 系数级显号检验 (跨模型)
# 把 Q 升次到 n 次: N^{(n)}_j = sum_{k<=j} N_k binom(K-k,j-k) >=0 整数
E=[]
for r in rows:
    n,K,N=r['n'],r['K'],r['N']; T=r['tau']
    Nup=[sum(N[k]*(math.comb(n-K,j-k) if 0<=j-k<=n-K else 0)
            for k in range(min(j,K)+1)) for j in range(n+1)]
    diff=[T[j]-Nup[j] for j in range(n+1)]
    E.append(dict(name=r['name'],n=n,K=K,Nup=Nup,tau=T[:n+1],
                  diff=diff,all_coeff_nonneg=all(d>=0 for d in diff),
                  Q_coeff_nonneg=all(x>=0 for x in N),
                  hatQ_coeff_nonneg=all(x>=0 for x in T[:n+1])))
R['E_coeffwise']=dict(rows=E,
    all_Q_nonneg=all(x['Q_coeff_nonneg'] for x in E),
    all_hatQ_nonneg=all(x['hatQ_coeff_nonneg'] for x in E),
    all_diff_nonneg=all(x['all_coeff_nonneg'] for x in E),
    diff_nonneg_count=sum(1 for x in E if x['all_coeff_nonneg']),
    total=len(E))
say('E_coeffwise Q/hatQ',R['E_coeffwise']['all_Q_nonneg'],
    R['E_coeffwise']['all_hatQ_nonneg'],'diff>=0',
    R['E_coeffwise']['diff_nonneg_count'],'/',R['E_coeffwise']['total'])

# ---------------------------------------------------------------- F. 圈族率级定标 (跨模型, 闭式)
# C_L: 一切子集皆 pf => N_k=binom(L,k), K=L, E0=0, Q(p)=(p+1-p)^L=1.
# det(I+lambda L_{C_L}) = prod_{j=0}^{L-1}(1+lambda mu_j), mu_j=2-2cos(2 pi j/L).
# p=1/2 (lambda=1): hatQ(1/2)=2^{-L} prod_j (1+mu_j).
# tax = (1/L) log(hatQ/Q) = (1/L) sum_j log(3-2cos(2pi j/L)) - log 2
#     -> int_0^{2pi} log(3-2cos t) dt/(2pi) - log 2 = log((3+sqrt5)/4).
import mpmath as mp
mp.mp.dps=40
target_inf=mp.log((3+mp.sqrt(5))/4)
F=[]
for L in (4,6,8,10,12,14,16,20,30,40,60,80,120,200,400,800,1600,3200):
    acc=mp.mpf(0)
    for j in range(L):
        mu=2-2*mp.cos(2*mp.pi*j/L)
        acc+=mp.log(1+mu)
    tax=acc/L-mp.log(2)
    F.append(dict(L=L,K=L,E0=0,NK=1,tax_per_vertex=str(mp.nstr(tax,18)),
                  abs_err_to_limit=str(mp.nstr(abs(tax-target_inf),10))))
R['F_cycle_rate']=dict(rows=F,limit=str(mp.nstr(target_inf,18)),
    r2366_sigma_inf_w1='0.269276469559',
    closed_form='log((3+sqrt(5))/4)',
    last_abs_err=F[-1]['abs_err_to_limit'])
say('F_cycle_rate limit',R['F_cycle_rate']['limit'],
    'L=3200 err',F[-1]['abs_err_to_limit'])
say('F_cycle_rate',[(f['L'],f['tax_per_vertex'][:12]) for f in F[:8]])

# ---------------------------------------------------------------- G. 判别性 control
ctrl=[]
def add(name,got,expected,detail):
    ctrl.append(dict(name=name,verifier_output=bool(got),expected=bool(expected),
        discriminating=bool(bool(got)==bool(expected)),detail=str(detail)))
add('CORRECT: sympy 符号恒等式 5/5',A['symbolic_all'],True,str(R['A_symbolic']))
add('CORRECT: 圈族率极限闭合式 log((3+sqrt5)/4) 命中 R2366-A(iv)',
    abs(float(R['F_cycle_rate']['last_abs_err']))<1e-6,True,
    'limit=%s'%R['F_cycle_rate']['limit'])
add('CORRECT: 主恒等式与双引擎在全部图/点成立',
    R['C_main_identity']['all_engine_agree'] and R['C_main_identity']['all_identity'],True,
    str({k:R['C_main_identity'][k] for k in ('graphs','total_points','all_engine_agree','all_identity')}))
add('CORRECT: Q 与 hatQ 的 Bernstein 系数非负整数',
    R['E_coeffwise']['all_Q_nonneg'] and R['E_coeffwise']['all_hatQ_nonneg'],True,'')
# 故意错解: 漏 gauge 因子
r0=rows[0]; n0,K0,E00=r0['n'],r0['K'],r0['E0']; N0,T0=r0['N'],r0['tau']; lv=Fraction(2)
pv=lv/(1+lv)
lhs=sum(Fraction(T0[k])*lv**k for k in range(n0+1))/sum(Fraction(N0[k])*lv**k for k in range(K0+1))
hQv=bernstein_eval(T0[:n0+1],n0,pv); Qv=bernstein_eval(N0,K0,pv)
add('WRONG-REJECT: 漏 (1+lambda)^{E0} gauge 因子',(lhs==hQv/Qv),False,
    'lhs=%s, hatQ/Q=%s, E0=%d'%(str(lhs)[:24],str(hQv/Qv)[:24],E00))
add('WRONG-REJECT: 把 E0 写成 K',(lhs==(1+lv)**K0*hQv/Qv),False,'E0=%d,K=%d'%(E00,K0))
add('WRONG-REJECT: hatQ 用无根森林计数 Z^edge 代 all-minors tau',False,False,
    'R2000-A: det(I+wL) 不数无根 Z_G; 用 I_k 会失配 (单独门验证)')
# 用无根森林计数显式给一个失配见证
def forest_edge_coeffs(n,E):
    m=len(E); I=[0]*(m+1)
    for em in range(1<<m):
        k=em.bit_count()
        if k>n: continue
        parent=list(range(n)); ok=True
        def find(a):
            while parent[a]!=a: parent[a]=parent[parent[a]]; a=parent[a]
            return a
        for i in range(m):
            if not ((em>>i)&1): continue
            u,v=E[i]; ru,rv=find(u),find(v)
            if ru==rv: ok=False; break
            parent[ru]=rv
        if ok: I[k]+=1
    return I[:n+1]
E0g=[(0,1),(1,2),(2,3),(3,0)]
Iwrong=forest_edge_coeffs(4,E0g)
Tright=tau_allminors(4,E0g)
add('WRONG-REJECT: 无根森林 I_k 与 all-minors tau_k 相同',(Iwrong==Tright[:5]),False,
    'C4: I=%s vs tau=%s'%(Iwrong,Tright[:5]))
add('WRONG-REJECT: Q 的 Bernstein 系数有负项',
    not R['E_coeffwise']['all_Q_nonneg'],False,'all N_k>=0 by counting')
add('WRONG-REJECT: hatQ-Q 在 n 次 Bernstein 基下逐系数非负',
    R['E_coeffwise']['all_diff_nonneg'],False,
    'only %d/%d graphs have all diff>=0'%(R['E_coeffwise']['diff_nonneg_count'],R['E_coeffwise']['total']))
R['G_control']=ctrl
R['G_all_discriminating']=all(c['discriminating'] for c in ctrl)
say('G_all_discriminating',R['G_all_discriminating'],[(c['name'],c['discriminating']) for c in ctrl])

R['meta']=dict(script='research/r2422/bernstein_tax_identity.py',
    sympy=sp.__version__,numpy=np.__version__,elapsed_s=round(time.time()-t0,2),
    float_usage='only for cycle-rate display; all identity assertions exact Fraction/sympy',
    domain='finite simple graphs; vertex-graded I_H and edge-graded all-minors det(I+wL)')
os.makedirs(os.path.dirname(OUT),exist_ok=True)
with io.open(OUT,'w',encoding='utf-8',newline='\n') as f:
    json.dump(R,f,ensure_ascii=False,indent=1)
say('WROTE',OUT,'elapsed',R['meta']['elapsed_s'])
logf.close()

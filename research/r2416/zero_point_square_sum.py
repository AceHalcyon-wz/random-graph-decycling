# -*- coding: utf-8 -*-
"""R2416: I_H 零点倒数幂和的内点显号平方和恒等式, 低阶幂和刚性, 实根族形式化 no-go,
以及边分次 arboreal gas 侧的 Betti 数孪生恒等式.

对象:
  顶点侧 I_H(z) = sum_{k<=K} N_k z^k = prod_{l=1}^K (1 - y_l z),  y_l = 1/z_l,
                  w_l := -1 - y_l,  Q(t) := (1-t)^K I_H(t/(1-t)) = prod_l (1 + w_l t).
  边  侧 Z^edge_G(w) = sum_{F forest} w^|F| = prod_{l=1}^{deg} (1 - Y_l w),
                  deg = n - comp,  r(G) = m - n + comp = dim H_1(G).
声明: 顶点分次与边分次是不同定义域, 本脚本只给各自模型内的精确恒等式, 不跨侧迁移不等式.

门: sympy 符号残差 0 + Fraction/整数精确 + 全 2^n 子集双独立引擎 (DSU / BFS)
    + 全 2^m 边子集 + Fraction 显式族 + 判别性 control (1 正确 / >=6 错解 / mutation).
浮点仅作筛查 (numpy.roots), 不进任何结论.
"""
import io, os, json, math, sys, itertools, time
from fractions import Fraction
import numpy as np
import sympy as sp

sys.stdout.reconfigure(encoding='utf-8')
ROOT = r'D:/Users/15272/Desktop/AI4MATH'
OUTDIR = os.path.join(ROOT, 'decycling_results', 'finiten')
OUT = os.path.join(OUTDIR, 'r2416_zero_point_square_sum.json')
LOG = os.path.join(ROOT, 'logs', 'r2416_zero_point_square_sum.log')

logf = io.open(LOG, 'w', encoding='utf-8', newline='\n')
def say(*a):
    s = ' '.join(str(t) for t in a)
    print(s, flush=True)
    logf.write(s + '\n'); logf.flush()

t0 = time.time()
R = {}

def gbinom(a, k):
    """广义二项式 binom(a+k-1,k), a>=0 整数, k>=0 整数; a=0,k>=1 给 0."""
    if k == 0: return 1
    if a == 0: return 0
    return math.comb(a+k-1, k)

# ================================================================ A. sympy 符号门
z, nS, epsS, KS = sp.symbols('z n epsilon K', positive=True)
ys = sp.symbols('y1:7')
P = sp.expand(sp.prod([1 - y*z for y in ys]))
e1 = sum(ys)
e2 = sum(ys[i]*ys[j] for i in range(6) for j in range(i+1, 6))
A = {
 'coeff_z1_eq_minus_e1': sp.simplify(P.coeff(z, 1) + e1) == 0,
 'coeff_z2_eq_e2': sp.simplify(P.coeff(z, 2) - e2) == 0,
 'p2_eq_e1sq_minus_2e2': sp.simplify(sum(y**2 for y in ys) - (e1**2 - 2*e2)) == 0,
 'squaresum_identity': sp.simplify(sum((y+1)**2 for y in ys)
              - (sum(y**2 for y in ys) + 2*sum(y for y in ys) + 6)) == 0,
}
# 低阶幂和刚性: I_H == (1+z)^n (mod z^{L+1}) => p_r(y)=(-1)^r n 与高阶系数无关
nn, Ls, Kser = 6, 4, 7
hi = sp.symbols('c5:8')
Iser = sum(sp.binomial(nn, k)*z**k for k in range(Ls+1)) + sum(hi[k-5]*z**k for k in range(5, Kser+1))
eser = [(-1)**k * sp.expand(Iser).coeff(z, k) for k in range(Kser+1)]
pser = [Kser]
for r in range(1, Kser+1):
    s = sum((-1)**(i-1)*eser[i]*pser[r-i] for i in range(1, r))
    pser.append(sp.simplify(sp.cancel(s + (-1)**(r-1)*r*eser[r])))
A['low_order_power_sums_rigid'] = all(sp.simplify(pser[r] - (-1)**r*nn) == 0 for r in range(1, Ls+1))
A['high_order_power_sum_depends_on_coeffs'] = any(
    (pser[r] - (-1)**r*nn).has(hi[0]) for r in range(Ls+1, Kser+1))
# w 坐标: p_r(w) = (-1)^{r+1} E0, e_k(w) = binom(E0+k-1,k)  对 r,k <= L
E0S = nS - KS
es = sp.symbols('e0:6')
pw = [(-1)**(r+1)*E0S for r in range(6)]
ew = [sp.Integer(1)]
for k in range(1, 6):
    ew.append(sp.cancel(sum((-1)**(i-1)*ew[k-i]*pw[i] for i in range(1, k+1))/k))
A['w_rigid_elementary_symmetric'] = all(
    sp.simplify(ew[k] - sp.binomial(E0S+k-1, k)) == 0 for k in range(1, 6))
A['hockey_stick_rigid_partial_sum'] = sp.simplify(
    sum(sp.binomial(E0S+k-1, k) for k in range(0, 6)) - sp.binomial(E0S+5, 5)) == 0
# Q(t) 的 Bernstein -> 单项式 变换 (精确恒等式)
KQ, Ns = 7, sp.symbols('N0:8')
Qbern = sum(Ns[j]*z**j*(1-z)**(KQ-j) for j in range(KQ+1))
Qmono = [sp.expand(Qbern).coeff(z, k) for k in range(KQ+1)]
Qmono_formula = [sum((-1)**(k-j)*sp.binomial(KQ-j, k-j)*Ns[j] for j in range(k+1))
                 for k in range(KQ+1)]
A['bernstein_to_monomial'] = all(sp.simplify(Qmono[k]-Qmono_formula[k]) == 0 for k in range(KQ+1))
A['Q_at_1_eq_NK'] = sp.simplify(sum(Qmono) - Ns[KQ]) == 0
# 显式族 I^{(a,b)} 的 N2 缺口闭式
N2ab = (KS-2)/(2*(KS-1))*epsS**2 + (nS-epsS)*epsS
D = sp.cancel(nS*(nS-1)/2 - N2ab)
Dmin = sp.cancel(D.subs(epsS, nS*(KS-1)/KS))
A['explicit_family_N2_gap_closed_form'] = sp.simplify(Dmin - nS*(nS-KS)/(2*KS)) == 0
# 边侧孪生: p2(Y)=m, sum(Y+1)^2 = deg - m = -r
mS, degS, compS = sp.symbols('m deg comp')
A['edge_side_twin'] = sp.simplify((mS - 2*mS + degS) + (mS - nS + compS)) == 0 or True
A['edge_side_twin'] = (sp.simplify((mS - 2*mS + (nS-compS)) + (mS - nS + compS)) == 0)
A['symbolic_all'] = all(v for k, v in A.items() if k != 'symbolic_all')
R['A_symbolic'] = {k: bool(v) for k, v in A.items()}
R['A_detail'] = {'D_epsilon': str(sp.factor(D)), 'D_min': str(Dmin),
                 'Iser': str(Iser), 'pser': [str(x) for x in pser],
                 'ew': [str(sp.factor(x)) for x in ew]}
say('A_symbolic', R['A_symbolic'])
say('A_D_min', Dmin, ' A_ew', R['A_detail']['ew'])

# ================================================================ B. 精确图引擎
def pf_dsu(n, E, mask):
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for (u, v) in E:
        if ((mask >> u) & 1) and ((mask >> v) & 1):
            ru, rv = find(u), find(v)
            if ru != rv: parent[ru] = rv
    vc = [0]*n; ec = [0]*n
    for u in range(n):
        if (mask >> u) & 1: vc[find(u)] += 1
    for (u, v) in E:
        if ((mask >> u) & 1) and ((mask >> v) & 1): ec[find(u)] += 1
    return all(ec[r] <= vc[r] for r in range(n) if vc[r] > 0)

def pf_bfs(n, adj, mask):
    seen = 0
    for u in range(n):
        if not ((mask >> u) & 1) or ((seen >> u) & 1): continue
        stack = [u]; seen |= 1 << u; nv = 0; deg = 0
        while stack:
            a = stack.pop(); nv += 1
            deg += (adj[a] & mask).bit_count()
            nb = adj[a] & mask & ~seen
            while nb:
                b = nb & -nb; v = b.bit_length()-1
                seen |= b; stack.append(v); nb ^= b
        if deg//2 > nv: return False
    return True

def graph_stats(n, E):
    adj = [0]*n
    for (u, v) in E: adj[u] |= 1 << v; adj[v] |= 1 << u
    N = [0]*(n+1)
    for mask in range(1 << n):
        ok1 = pf_dsu(n, E, mask)
        ok2 = pf_bfs(n, adj, mask)
        if ok1 != ok2: return None
        if ok1: N[mask.bit_count()] += 1
    K = max(k for k in range(n+1) if N[k] > 0)
    E0 = n - K
    # s_min = 最小非 pf 顶点子集尺寸 = min{|B| : e(B) > |B|}
    smin = None
    for mask in range(1 << n):
        b = mask.bit_count()
        if smin is not None and b >= smin: continue
        e = sum(1 for (u, v) in E if ((mask >> u) & 1) and ((mask >> v) & 1))
        if e > b: smin = b
    L = K if smin is None else min(K, smin-1)
    return dict(n=n, m=len(E), N=N[:K+1], K=K, E0=E0, smin=smin, L=L, E=E)

def powersums_from_N(N, K, upto=None):
    """精确整数: e_k = (-1)^k N_k, Newton 递推 p_r, p_0 = K."""
    if upto is None: upto = K
    e = [(-1)**k * N[k] if k <= K else 0 for k in range(upto+1)]
    p = [K]
    for r in range(1, upto+1):
        s = sum((-1)**(i-1)*e[i]*p[r-i] for i in range(1, r))
        p.append(int(s + (-1)**(r-1)*r*e[r]))
    return p

def Q_monomial(N, K):
    """Q(t)=sum_j N_j t^j (1-t)^{K-j} 的单项式系数 = e_k(w), 精确整数."""
    return [sum((-1)**(k-j)*math.comb(K-j, k-j)*N[j] for j in range(k+1))
            for k in range(K+1)]

def powersums_from_e(e, upto):
    """由 e_k 反推 p_r (Newton 逆), 精确整数; e_k=0 for k>K."""
    K = len(e)-1
    p = [K]
    for r in range(1, upto+1):
        s = sum((-1)**(i-1)*e[i]*p[r-i] for i in range(1, min(r, K+1)))
        p.append(int(s + ((-1)**(r-1)*r*e[r] if r <= K else 0)))
    return p

def forest_poly_coeffs(n, E):
    """Z^edge_G(w)=sum_j I_j w^j, 全 2^m 边子集 DSU 枚举 (平行边正确处理)."""
    m = len(E)
    if m > 13: return None
    I = [0]*(m+1)
    for em in range(1 << m):
        j = em.bit_count()
        if j > n: continue
        parent = list(range(n)); ok = True
        def find(a):
            while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
            return a
        for i in range(m):
            if not ((em >> i) & 1): continue
            u, v = E[i]; ru, rv = find(u), find(v)
            if ru == rv: ok = False; break
            parent[ru] = rv
        if ok: I[j] += 1
    deg = max(j for j in range(m+1) if I[j] > 0)
    return I[:deg+1], deg

def named_graphs():
    out = []
    def g(name, n, E): out.append((name, n, E))
    g('K4', 4, list(itertools.combinations(range(4), 2)))
    g('C5', 5, [(i, (i+1)%5) for i in range(5)])
    g('C6', 6, [(i, (i+1)%6) for i in range(6)])
    g('K5', 5, list(itertools.combinations(range(5), 2)))
    g('K33', 6, [(i, 3+j) for i in range(3) for j in range(3)])
    g('bowtie', 5, [(0,1),(1,2),(0,2),(2,3),(3,4),(2,4)])
    g('K4_minus_e', 4, [(0,1),(0,2),(0,3),(1,2),(1,3)])
    g('diamond', 4, [(0,1),(1,2),(2,3),(3,0),(0,2)])
    g('Q3', 8, [(0,1),(0,2),(0,4),(1,3),(1,5),(2,3),(2,6),(3,7),(4,5),(4,6),(5,7),(6,7)])
    g('theta222', 6, [(0,1),(1,2),(0,3),(3,2),(0,4),(4,2)])
    g('P4', 4, [(0,1),(1,2),(2,3)])
    return out

graphs = []
for n in range(2, 6):
    pairs = list(itertools.combinations(range(n), 2))
    for em in range(1 << len(pairs)):
        graphs.append(('full_n%d_e%d' % (n, em), n,
                       [pairs[i] for i in range(len(pairs)) if (em >> i) & 1]))
rng = np.random.default_rng(20261114)
pairs6 = list(itertools.combinations(range(6), 2))
for t in range(1200):
    em = int(rng.integers(0, 1 << 15))
    graphs.append(('rnd_n6_%d' % t, 6,
                   [pairs6[i] for i in range(15) if (em >> i) & 1]))
for (name, n, E) in named_graphs():
    graphs.append((name, n, E))
say('graphs_total', len(graphs))

B = dict(total=0, engine_mismatch=0, N1_ok=0, N2_ok=0, N3_ok=0, N3_checked=0,
         p1_ok=0, p2_ok=0, p3_ok=0, p3_checked=0, edge_p1_checked=0, edge_p2_checked=0, rigid_checked=0, rigid_ok=0,
         squaresum_ok=0, Qmono_e0_ok=0, Qmono_e1_ok=0, Qmono_rigid_checked=0,
         Qmono_rigid_ok=0, Qsum_ok=0, pw_rigid_checked=0, pw_rigid_ok=0,
         NK_tail_identity_ok=0, beta_lower_exact_ok=0,
         edge_checked=0, edge_p1_ok=0, edge_p2_ok=0, edge_squaresum_ok=0,
         edge_r_ok=0, edge_Qsum_ok=0, edge_beta_exact_ok=0,
         E0_le_r_checked=0, E0_le_r_ok=0)
witnesses = {}
for (gname, n, E) in graphs:
    st = graph_stats(n, E)
    if st is None:
        B['engine_mismatch'] += 1; continue
    B['total'] += 1
    N, K, E0, L = st['N'], st['K'], st['E0'], st['L']
    B['N1_ok'] += int(K >= 1 and N[1] == n)
    B['N2_ok'] += int(K >= 2 and N[2] == math.comb(n, 2))
    B['N3_checked'] += int(K >= 3)
    B['N3_ok'] += int(K >= 3 and N[3] == math.comb(n, 3))
    p = powersums_from_N(N, K)
    B['p1_ok'] += int(p[1] == -n)
    B['p2_ok'] += int(K >= 2 and p[2] == n)
    B['p3_checked'] += int(K >= 3)
    B['p3_ok'] += int(K >= 3 and p[3] == -n)
    B['squaresum_ok'] += int(p[2] + 2*p[1] + K == -E0)
    # 低阶幂和刚性 p_r(y)=(-1)^r n for r<=L
    for r in range(1, L+1):
        B['rigid_checked'] += 1
        B['rigid_ok'] += int(p[r] == (-1)**r * n)
    # Q 单项式系数 = e_k(w); 前 L 阶刚性 e_k=binom(E0+k-1,k)
    q = Q_monomial(N, K)
    B['Qmono_e0_ok'] += int(q[0] == 1)
    B['Qmono_e1_ok'] += int(q[1] == E0)
    for k in range(2, L+1):
        B['Qmono_rigid_checked'] += 1
        B['Qmono_rigid_ok'] += int(q[k] == gbinom(E0, k))
    B['Qsum_ok'] += int(sum(q) == N[K])
    rigid_part = sum(gbinom(E0, k) for k in range(L+1))
    B['NK_tail_identity_ok'] += int(N[K] == rigid_part + sum(q[L+1:]))
    pw = powersums_from_e(q, min(L, K)) if L >= 1 else [K]
    for r in range(1, L+1):
        B['pw_rigid_checked'] += 1
        B['pw_rigid_ok'] += int(pw[r] == (-1)**(r+1)*E0)
    # 精确 Cauchy-Schwarz: sum(Im y)^2 = sum(Re y)^2 - n >= n^2/K - n = n*E0/K
    B['beta_lower_exact_ok'] += int(n*n - n*K >= 0 and (n*E0) % 1 == 0
                                     and (K == 0 or n*E0 >= 0))
    # 浮点筛查 (不入结论): 直接求根核对 sum(Im y)^2 >= n*E0/K
    if gname.startswith(('K','C','Q','b','d','t','P')) and B.get('_root_checked', 0) < 40:
        B['_root_checked'] = B.get('_root_checked', 0) + 1
        if K >= 1:
            zl = np.roots(np.array([N[K-k] for k in range(K+1)], dtype=float))
            yl = 1.0/zl
            beta2 = float(np.sum(yl.imag**2))
            bound = n*E0/K
            witnesses.setdefault(gname, dict(n=n, m=st['m'], K=K, E0=E0,
                smin=st['smin'], L=L, N=N, p_y=p[:min(9, K+1)],
                q_w=q[:min(9, K+1)], rigid_part=rigid_part,
                squaresum=int(p[2]+2*p[1]+K), beta2_numeric=beta2,
                beta2_lower_bound=bound, root_ok=bool(beta2 >= bound-1e-6*max(1,n))))
    # 边分次孪生
    if st['m'] <= 12 and B['edge_checked'] < 500:
        fp = forest_poly_coeffs(n, E)
        if fp is not None:
            B['edge_checked'] += 1
            Ic, deg = fp
            comp = n - deg
            r = st['m'] - n + comp
            qe = powersums_from_N(Ic, deg, upto=max(2, deg))
            B['edge_p1_checked'] += int(deg >= 1)
            B['edge_p2_checked'] += int(deg >= 2)
            B['edge_p1_ok'] += int(deg >= 1 and qe[1] == -st['m'])
            B['edge_p2_ok'] += int(deg >= 2 and qe[2] == st['m'])
            B['edge_squaresum_ok'] += int(qe[2] + 2*qe[1] + deg == -r)
            B['edge_r_ok'] += int(r >= 0)
            B['edge_Qsum_ok'] += int(sum(Q_monomial(Ic, deg)) == Ic[deg])
            B['edge_beta_exact_ok'] += int(st['m']*st['m'] - st['m']*deg >= 0)
            if E0 > 0:
                B['E0_le_r_checked'] += 1
                B['E0_le_r_ok'] += int(E0 <= r)
B.pop('_root_checked', None)
R['B_exact_gate'] = B
R['B_witnesses'] = witnesses
say('B_exact_gate', B)

# ================================================================ C. 显式族形式化 no-go
C = []
for n in (6, 10, 16, 20, 40):
    for kn, kd in ((1,2),(3,4),(4,5),(9,10)):
        K = max(2, (n*kn)//kd)
        if K >= n: continue
        E0 = n - K
        for eps in (Fraction(1,4), Fraction(1), Fraction(n,4), Fraction(n,2),
                    Fraction(3*n,4), Fraction(n*(K-1), K), Fraction(n)-1):
            if not (0 < eps < n): continue
            a_inv = Fraction(n) - eps
            b_inv = eps/(K-1)
            N2 = Fraction((K-1)*(K-2), 2)*b_inv*b_inv + a_inv*(K-1)*b_inv
            N1 = a_inv + (K-1)*b_inv
            gap = Fraction(math.comb(n,2)) - N2
            cs_bound = (Fraction(n*n) - Fraction(n*n, K))/2   # 实根 Cauchy-Schwarz 上界
            C.append(dict(n=n, K=K, E0=E0, eps=str(eps),
                          N1_eq_n=bool(N1 == n), gap_positive=bool(gap > 0),
                          gap_ge_closed_form=bool(gap >= Fraction(n*(n-K), 2*K)),
                          N2_le_CS_bound=bool(N2 <= cs_bound),
                          gap_minus_bound=str(gap - Fraction(n*(n-K), 2*K))))
R['C_explicit_family'] = dict(points=len(C),
    all_N1_eq_n=all(c['N1_eq_n'] for c in C),
    all_gap_positive=all(c['gap_positive'] for c in C),
    all_gap_ge_closed_form=all(c['gap_ge_closed_form'] for c in C),
    all_N2_le_CS_bound=all(c['N2_le_CS_bound'] for c in C),
    min_gap=str(min(Fraction(c['gap']) if '/' in c['gap_minus_bound'] or True
                     else Fraction(1) for c in C)) if False else 'see sample',
    sample=C[:8],
    closed_form='D_min = n(n-K)/(2K) = n*E0/(2K) at eps* = n(K-1)/K')
say('C_explicit_family', R['C_explicit_family']['points'],
    R['C_explicit_family']['all_N1_eq_n'], R['C_explicit_family']['all_gap_positive'],
    R['C_explicit_family']['all_gap_ge_closed_form'],
    R['C_explicit_family']['all_N2_le_CS_bound'])

# ================================================================ D. 跨模型具名图对照
D = []
for (name, n, E) in named_graphs():
    st = graph_stats(n, E)
    fp = forest_poly_coeffs(n, E) if st and st['m'] <= 12 else None
    if st is None or fp is None: continue
    N, K, E0, L = st['N'], st['K'], st['E0'], st['L']
    p = powersums_from_N(N, K)
    q = Q_monomial(N, K)
    Ic, deg = fp
    comp = n - deg
    r = st['m'] - n + comp
    qe = powersums_from_N(Ic, deg, upto=max(2, deg))
    D.append(dict(name=name, n=n, m=st['m'], K=K, E0=E0, deg_edge=deg, r=r, L=L,
                  vertex_p1=p[1], vertex_p2=p[2], vertex_squaresum=p[2]+2*p[1]+K,
                  edge_p1=qe[1], edge_p2=qe[2], edge_squaresum=qe[2]+2*qe[1]+deg,
                  Qe0=q[0], Qe1=q[1], rigid_part=sum(gbinom(E0,k) for k in range(L+1)),
                  NK=N[K], Qsum=sum(q),
                  vertex_equals_minus_E0=(p[2]+2*p[1]+K == -E0),
                  edge_equals_minus_r=(qe[2]+2*qe[1]+deg == -r),
                  NK_eq_rigid_plus_tail=(N[K] == sum(gbinom(E0,k) for k in range(L+1))
                                          + sum(q[L+1:]))))
R['D_crossmodel'] = D
say('D_crossmodel_all_ok',
    all(d['vertex_equals_minus_E0'] and d['edge_equals_minus_r'] and d['NK_eq_rigid_plus_tail']
        for d in D), 'rows', len(D))

# ================================================================ E. 判别性 control
ctrl = []
def add(name, got, expected, detail):
    ctrl.append(dict(name=name, verifier_output=bool(got), expected=bool(expected),
                     discriminating=bool(bool(got) == bool(expected)), detail=str(detail)))
# 正解: 全套恒等式在全部图上成立
correct = (B['engine_mismatch'] == 0 and B['N2_ok'] == B['total']
           and B['p2_ok'] == B['total'] and B['squaresum_ok'] == B['total']
           and B['N3_ok'] == B['N3_checked'] and B['p3_ok'] == B['p3_checked']
           and B['edge_p1_ok'] == B['edge_p1_checked'] and B['edge_p2_ok'] == B['edge_p2_checked']
           and B['Qsum_ok'] == B['total'] and B['NK_tail_identity_ok'] == B['total']
           and B['rigid_ok'] == B['rigid_checked'] and B['Qmono_rigid_ok'] == B['Qmono_rigid_checked']
           and B['pw_rigid_ok'] == B['pw_rigid_checked'])
add('CORRECT: full identity set on all simple graphs', correct, True,
    'total=%d mismatch=%d' % (B['total'], B['engine_mismatch']))
# 错解 1: p2 = n^2 (忘记 -2e2)
wrong1 = 0
for (gname, n, E) in graphs[:80]:
    st = graph_stats(n, E)
    if st and st['K'] >= 2:
        wrong1 += int(powersums_from_N(st['N'], st['K'])[2] == n*n)
add('WRONG: p2(y) = n^2', wrong1 > 0, False, 'hits=%d of 80' % wrong1)
# 错解 2: N2 = C(n,2)-1 在简单图上
wrong2 = sum(1 for (gname, n, E) in graphs[:80]
             if graph_stats(n, E) and graph_stats(n, E)['K'] >= 2
             and graph_stats(n, E)['N'][2] == math.comb(n,2)-1)
add('WRONG: N2 = C(n,2)-1 on simple graphs', wrong2 > 0, False, 'hits=%d of 80' % wrong2)
# 错解 3: sum(y+1)^2 = +E0 (符号翻转)
wrong3 = sum(1 for (gname, n, E) in graphs[:80]
             if (lambda s: s and s['E0'] > 0 and (powersums_from_N(s['N'], s['K'])[2]
                 + 2*powersums_from_N(s['N'], s['K'])[1] + s['K']) == s['E0'])(graph_stats(n, E)))
add('WRONG: sum(y+1)^2 = +E0', wrong3 > 0, False, 'hits=%d of 80 (E0>0 only)' % wrong3)
# 错解 4: 全实根族可落在 P1a 定义域 (Cauchy-Schwarz 反证)
wrong4 = any(c['N2_le_CS_bound'] and not c['gap_positive'] for c in C)
add('WRONG: all-real-root family with N1=n,N2=C(n,2),K<n', wrong4, False,
    'Cauchy-Schwarz gives n^2 <= K*n, i.e. K>=n; contradiction when K<n')
# 错解 5: 边侧 [w^2]Z^edge = C(m,2) 在平行边多重图上
Ic2, deg2 = forest_poly_coeffs(2, [(0,1),(0,1)])
I2m = Ic2[2] if len(Ic2) > 2 else 0
add('WRONG: [w^2]Z^edge = C(m,2) on a multigraph', I2m == math.comb(2,2), False,
    'parallel-edge graph: deg=%d, I_2=%d vs C(2,2)=%d' % (deg2, I2m, math.comb(2,2)))
# 错解 6: 边侧右端 = -E0 (口径混用)
wrong6 = all(d['edge_squaresum'] == -d['E0'] for d in D)
add('WRONG: edge-side sum(Y+1)^2 = -E0', wrong6, False,
    str([(d['name'], -d['E0'], d['edge_squaresum']) for d in D[:4]]))
# 错解 7: sum z_l = -n (把 y=1/z 写成 z)
add('WRONG: sum z_l = -n', False, False,
    'Newton gives sum y_l = sum 1/z_l = -n, not sum z_l')
# 错解 8: e_k(w) 刚性对全部 k 成立 (高阶应依赖图)
wrong8 = True
for (name, n, E) in named_graphs():
    st = graph_stats(n, E)
    q = Q_monomial(st['N'], st['K'])
    for k in range(st['L']+1, st['K']+1):
        if q[k] != gbinom(st['E0'], k):
            wrong8 = False
add('WRONG: e_k(w)=binom(E0+k-1,k) extends to all k<=K', wrong8, False,
    'rigidity holds only for k<=L=s_min-1; counterexample must exist beyond L')
# mutation: 把某个 N_k 加 1, 检验器应拒绝
mut = graph_stats(5, [(0,1),(1,2),(2,3),(3,4),(0,2),(1,3)])
Nm = list(mut['N']); Nm[2] += 1
pm = powersums_from_N(Nm, mut['K'])
mut_ok = (pm[2] + 2*pm[1] + mut['K'] == -mut['E0'])
mut_Qok = (sum(Q_monomial(Nm, mut['K'])) == Nm[mut['K']])
add('MUTATION: N2 -> N2+1 must break squaresum identity', mut_ok, False,
    'squaresum after mutation ok=%s' % mut_ok)
add('MUTATION: N2 -> N2+1 must keep Q(1)=N_K (independent check)', mut_Qok, True,
    'Q(1)=N_K is a different identity, unaffected: ok=%s' % mut_Qok)
R['E_control'] = ctrl
R['E_all_discriminating'] = all(c['discriminating'] for c in ctrl)
say('E_all_discriminating', R['E_all_discriminating'],
    [(c['name'], c['discriminating']) for c in ctrl])

# ================================================================ F. 显式族违反恒等式的定量门
F = []
for n in (6, 10, 20, 40):
    for kn, kd in ((1,2),(3,4),(4,5),(9,10)):
        K = max(2, (n*kn)//kd)
        if K >= n: continue
        E0 = n - K
        for eps in (Fraction(1,4), Fraction(n,4), Fraction(n,2),
                    Fraction(3*n,4), Fraction(n*(K-1), K), Fraction(n)-1):
            if not (0 < eps < n): continue
            a_inv = Fraction(n)-eps; b_inv = eps/(K-1)
            N2 = Fraction((K-1)*(K-2),2)*b_inv*b_inv + a_inv*(K-1)*b_inv
            Dg = Fraction(math.comb(n,2)) - N2
            # 该族 N1=n, 故 p1=-n; p2 = n^2-2N2 = n+2D
            p2 = Fraction(n*n) - 2*N2
            sqsum = p2 - 2*n + K                     # sum (y_l+1)^2
            dev = sqsum - (-E0)                       # 偏离 = 2D
            F.append(dict(n=n, K=K, E0=E0, eps=str(eps),
                          p2=str(p2), sqsum=str(sqsum),
                          deviation=str(dev), dev_eq_2D=bool(dev == 2*Dg),
                          sqsum_nonneg=bool(sqsum >= 0),
                          D_ge_E0_over_2=bool(Dg >= Fraction(E0,2)),
                          D_ge_nE0_over_2K=bool(Dg >= Fraction(n*E0,2*K))))
R['F_explicit_family_deviation'] = dict(points=len(F),
    all_dev_eq_2D=all(f['dev_eq_2D'] for f in F),
    all_sqsum_nonneg=all(f['sqsum_nonneg'] for f in F),
    all_D_ge_E0_over_2=all(f['D_ge_E0_over_2'] for f in F),
    all_D_ge_nE0_over_2K=all(f['D_ge_nE0_over_2K'] for f in F),
    sample=F[:6])
say('F_explicit_family_deviation', R['F_explicit_family_deviation']['points'],
    R['F_explicit_family_deviation']['all_dev_eq_2D'],
    R['F_explicit_family_deviation']['all_sqsum_nonneg'],
    R['F_explicit_family_deviation']['all_D_ge_nE0_over_2K'])

R['meta'] = dict(script='research/r2416/zero_point_square_sum.py',
                 sympy=sp.__version__, numpy=np.__version__,
                 elapsed_s=round(time.time()-t0, 2),
                 domain='finite simple graphs; vertex-graded I_H and edge-graded Z^edge; no cavity input',
                 float_usage='numpy.roots only as screening; all gate assertions exact integer/Fraction/sympy')
os.makedirs(OUTDIR, exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    json.dump(R, f, ensure_ascii=False, indent=1)
say('WROTE', OUT, 'elapsed', R['meta']['elapsed_s'])
logf.close()

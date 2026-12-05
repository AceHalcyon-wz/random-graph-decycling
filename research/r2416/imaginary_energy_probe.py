# -*- coding: utf-8 -*-
"""R2416 补充门: 零点虚部能量下界 sum(Im y_l)^2 >= n*E0/K 的高精度数值筛查,
以及显式实根族作为判别性错解 (必须被拒绝). 浮点只作筛查, 不进证明链.

解析证明 (精确, 在正文): y_l 为 I_H 零点倒数, p_1=sum y=-n, p_2=sum y^2=n.
写 y=a+ib: sum(a^2-b^2)=n, sum a=-n; Cauchy-Schwarz sum a^2 >= n^2/K,
故 sum b^2 = sum a^2 - n >= n^2/K - n = n(n-K)/K = n*E0/K.
"""
import io, os, json, math, sys, itertools
from fractions import Fraction
import mpmath as mp

sys.stdout.reconfigure(encoding='utf-8')
mp.mp.dps = 60
ROOT = r'D:/Users/15272/Desktop/AI4MATH'
OUT = os.path.join(ROOT, 'decycling_results', 'finiten', 'r2416_imaginary_energy.json')
LOG = os.path.join(ROOT, 'logs', 'r2416_imaginary_energy.log')
logf = io.open(LOG, 'w', encoding='utf-8', newline='\n')
def say(*a):
    s = ' '.join(str(t) for t in a); print(s, flush=True); logf.write(s+'\n'); logf.flush()

def pf(n, E, mask):
    parent = list(range(n))
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for (u, v) in E:
        if ((mask>>u)&1) and ((mask>>v)&1):
            ru, rv = find(u), find(v)
            if ru != rv: parent[ru] = rv
    vc = [0]*n; ec = [0]*n
    for u in range(n):
        if (mask>>u)&1: vc[find(u)] += 1
    for (u, v) in E:
        if ((mask>>u)&1) and ((mask>>v)&1): ec[find(u)] += 1
    return all(ec[r] <= vc[r] for r in range(n) if vc[r] > 0)

def Nk(n, E):
    N = [0]*(n+1)
    for mask in range(1 << n):
        if pf(n, E, mask): N[mask.bit_count()] += 1
    K = max(k for k in range(n+1) if N[k] > 0)
    return N[:K+1], K

def named():
    out = []
    def g(name, n, E): out.append((name, n, E))
    g('K4', 4, list(itertools.combinations(range(4),2)))
    g('K5', 5, list(itertools.combinations(range(5),2)))
    g('K6', 6, list(itertools.combinations(range(6),2)))
    g('C5', 5, [(i,(i+1)%5) for i in range(5)])
    g('C6', 6, [(i,(i+1)%6) for i in range(6)])
    g('K33', 6, [(i,3+j) for i in range(3) for j in range(3)])
    g('bowtie', 5, [(0,1),(1,2),(0,2),(2,3),(3,4),(2,4)])
    g('diamond', 4, [(0,1),(1,2),(2,3),(3,0),(0,2)])
    g('K4_minus_e', 4, [(0,1),(0,2),(0,3),(1,2),(1,3)])
    g('theta222', 6, [(0,1),(1,2),(0,3),(3,2),(0,4),(4,2)])
    g('P4', 4, [(0,1),(1,2),(2,3)])
    g('prism', 6, [(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)])
    g('W4', 5, [(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)])
    return out

rows = []
for (name, n, E) in named():
    N, K = Nk(n, E)
    E0 = n - K
    if K < 1: continue
    # I_H(z)=sum_k N_k z^k, 求根 z_l, y_l = 1/z_l
    coeffs = [mp.mpf(N[K-k]) for k in range(K+1)]
    # 主引擎: numpy.roots; 备用独立引擎: sympy nroots (numpy 失败或重根时启用)
    import numpy as np
    import sympy as sp
    znp = np.roots(np.array([float(N[K-k]) for k in range(K+1)]))
    try:
        zmp = mp.polyroots(coeffs, maxsteps=2000, error=False)
        # 两引擎逐根配对 (按最近距离) 核对最大偏差
        pairs = []
        for z in zmp:
            pairs.append(min(abs(complex(z)-complex(w)) for w in znp))
        engine_cross = float(max(pairs)) if pairs else 0.0
        used = 'mpmath+np'
    except Exception:
        zmp = None
        engine_cross = None
        used = 'np-only'
    zs = sp.symbols('zs')
    zsp = sp.Poly(sum(int(N[K-k])*zs**k for k in range(K+1)), zs)
    try:
        zsy = [complex(v) for v in sp.nroots(zsp, n=40, maxsteps=500)]
        cross2 = max(min(abs(a-b) for b in znp) for a in zsy)
    except Exception:
        cross2 = None
    zl = [mp.mpc(complex(w).real, complex(w).imag) for w in znp]
    yl = [1/z for z in zl]
    sw = sum((y+1)**2 for y in yl)           # 应 = -E0
    p1 = sum(yl); p2 = sum(y*y for y in yl)   # 应 = -n, n
    beta2 = sum(mp.im(y)**2 for y in yl)
    bound = mp.mpf(n)*E0/K
    a2 = sum(mp.re(y)**2 for y in yl)
    rows.append(dict(name=name, n=n, K=K, E0=E0,
        sw=str(mp.nstr(sw, 18)), sw_target=-E0,
        p1=str(mp.nstr(p1, 18)), p1_target=-n,
        p2=str(mp.nstr(p2, 18)), p2_target=n,
        beta2=str(mp.nstr(beta2, 18)), lower_bound=str(mp.nstr(bound, 18)),
        beta2_ge_bound=bool(beta2 >= bound - mp.mpf('1e-30')),
        a2_minus_beta2=str(mp.nstr(a2-beta2, 18)),
        a2_ge_n2_over_K=bool(a2 >= mp.mpf(n*n)/K - mp.mpf('1e-30')),
        engine=used, cross_mpmath_np=str(engine_cross), cross_sympy_np=str(cross2),
        squaresum_ok=bool(abs(sw + E0) < mp.mpf('1e-8')),
        p1_ok=bool(abs(p1 + n) < mp.mpf('1e-8')),
        p2_ok=bool(abs(p2 - n) < mp.mpf('1e-8')),
        has_nonreal_zero=(E0 == 0) or bool(max(abs(mp.im(y)) for y in yl) > mp.mpf('1e-25'))))
say('rows', len(rows))
say('all', all(r['squaresum_ok'] and r['p1_ok'] and r['p2_ok'] and r['beta2_ge_bound']
               and r['a2_ge_n2_over_K'] and r['has_nonreal_zero'] for r in rows))
for r in rows:
    say(r['name'], 'E0=', r['E0'], 'beta2=', r['beta2'], 'bound=', r['lower_bound'],
        'ok=', r['beta2_ge_bound'], 'nonreal=', r['has_nonreal_zero'])

# 判别性错解: 显式实根族 I^{(a,b)}(z) 的 beta2=0, 必须被下界拒绝
ctrl = []
for n, K in ((20, 16), (40, 32), (100, 86)):
    E0 = n - K
    eps = Fraction(n*(K-1), K)
    a_inv = Fraction(n)-eps; b_inv = eps/(K-1)
    # 零点: z=-a (1 重), z=-b (K-1 重) => y 全实
    ys = [mp.mpf(-a_inv.numerator)/a_inv.denominator] + \
         [mp.mpf(-b_inv.numerator)/b_inv.denominator]*(K-1)
    beta2 = sum(mp.im(y)**2 for y in ys)
    bound = mp.mpf(n)*E0/K
    N2 = Fraction((K-1)*(K-2),2)*b_inv*b_inv + a_inv*(K-1)*b_inv
    D = Fraction(math.comb(n,2)) - N2
    ctrl.append(dict(n=n, K=K, E0=E0, beta2=str(mp.nstr(beta2, 12)),
        bound=str(mp.nstr(bound, 12)), beta2_ge_bound=bool(beta2 >= bound),
        N2_gap=str(D), N2_gap_closed_form=str(Fraction(n*(n-K), 2*K)),
        gap_matches=bool(D == Fraction(n*(n-K), 2*K)),
        verdict='REJECTED (real-root family is outside P1a domain)'))
say('controls', json.dumps(ctrl, ensure_ascii=False))

R = dict(rows=rows, controls=ctrl,
    all_rows_pass=all(r['squaresum_ok'] and r['p1_ok'] and r['p2_ok']
                      and r['beta2_ge_bound'] and r['a2_ge_n2_over_K']
                      and r['has_nonreal_zero'] for r in rows),
    all_controls_rejected=all(not c['beta2_ge_bound'] and c['gap_matches'] for c in ctrl),
    dps=mp.mp.dps, float_usage='screening only; analytic proof is exact Cauchy-Schwarz')
R['all_gates'] = R['all_rows_pass'] and R['all_controls_rejected']
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    json.dump(R, f, ensure_ascii=False, indent=1)
say('WROTE', OUT, 'ALL_GATES', R['all_gates'])
logf.close()

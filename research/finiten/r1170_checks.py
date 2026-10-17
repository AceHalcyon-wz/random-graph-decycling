# -*- coding: utf-8 -*-
"""R1170 符号/小 n 核验（A53）。
(1) 锁定常数与积分：H(kappa_q)、cap 积分 0.4542n、F(alpha) 门槛 0.912、需求 0.3954n。
(2) 严格 cap：L_k <= -log[(1-p)^k + k p (1-p)^(k-1)] 的 n=26 读数。
(3) GAP-29' 勘误：gbar_{kmax-1} >= (n-k+1)*P(Binom(k,p)<=1) 于 n=26。
(4) 精确边缘律：n<=5 全图枚举，检验 P(deg_A(v)=j)=C(k,j)p^j(1-p)^(k-j) 与
    扩展恒等式 sum_{A in A_k} g(A) = (k+1) N_{k+1}（用期望形式逐位核对）。
"""
import itertools, math
from fractions import Fraction

import numpy as np
import sympy as sp


def core_frac(c):
    lam = sp.symbols('lam', positive=True)
    sol = sp.nsolve(sp.Eq(lam, c * (1 - sp.exp(-lam))), lam, 2.5)
    lam = float(sol)
    rho = 1 - math.exp(-lam)
    n2 = 1 - math.exp(-lam) * (1 + lam)
    return lam, rho, n2


def part1():
    out = {}
    c = 3.0
    lam, rho, n2 = core_frac(c)
    kq = 1 - 0.13480
    H = lambda x: -x * math.log(x) - (1 - x) * math.log(1 - x)
    Hg = H(kq)
    cap_int = sp.integrate(sp.sympify('x - log(1+x)'), ('x', 0, c * kq)) / c
    F = lambda a: (lambda U: (U**2 / 2 - (1 + U) * math.log(1 + U) + U) / (c * a))(c * kq * a)
    A_ann = H(kq) - c * kq**2 / 2 + kq * math.log(c * kq) + 1 / (2 * c)
    out['lam'] = lam
    out['rho'] = rho
    out['n2'] = n2
    out['kq'] = kq
    out['H(kq)'] = Hg
    out['int_cap'] = float(cap_int)
    out['F(1)'] = F(1.0)
    out['F(0.912)'] = F(0.912)
    out['F(0.9)'] = F(0.9)
    out['A_ann(kq)'] = A_ann
    out['H-A'] = Hg - A_ann
    out['ratio_need'] = Hg / float(cap_int)
    # 由 F(alpha*)=H 求 alpha*
    lo, hi = 0.5, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if F(mid) < Hg:
            lo = mid
        else:
            hi = mid
    out['alpha_star'] = (lo + hi) / 2
    # 核心记账（fringe 分解）
    m2 = n2 * (c * rho * rho / n2) / 2
    Ffr = 1 - n2
    e_cf_plus_ef = c / 2 - m2
    out['m2'] = m2
    out['fringe'] = Ffr
    out['e_f+e_cf'] = e_cf_plus_ef
    out['tau_ng'] = (Ffr - e_cf_plus_ef)
    out['isolated'] = math.exp(-c)
    return out


def part2(n, c, kmax):
    p = c / n
    o = {}
    f = lambda k: (1 - p) ** k + k * p * (1 - p) ** (k - 1)
    o['(1-p)^k+kp(1-p)^(k-1) @k=kmax-1'] = f(kmax - 1)
    o['gbar_lower @kmax-1'] = (n - kmax + 1) * f(kmax - 1)
    o['Lambda_upper @kmax-1'] = -math.log(f(kmax - 1))
    o['Lambda_cap(c*kq)'] = c * (1 - 0.13480) - math.log(1 + c * (1 - 0.13480))
    o['claim_kmax/exp(R_n)'] = kmax * math.exp(-3.68)
    return o


def brute(n, p):
    """n<=5：全图枚举，返回 (E[N_k], E[g-sum], E[#pairs with deg=j], E[#pairs]) 用于核对。"""
    edges = list(itertools.combinations(range(n), 2))
    m = len(edges)
    rows = []
    for mask in range(1 << m):
        adj = [set() for _ in range(n)]
        for i, (u, v) in enumerate(edges):
            if mask >> i & 1:
                adj[u].add(v); adj[v].add(u)
        w = p ** binom(mask) * (1 - p) ** (m - binom(mask))
        rows.append((adj, w))
    return rows


def binom(mask):
    return bin(int(mask)).count('1')


def is_pf(n, adj, S):
    """S: 顶点子集（list）；检查 G[S] 每分量 e<=v。"""
    Sset = set(S)
    seen = set()
    e = 0
    for u in S:
        for v in adj[u]:
            if v in Sset and u < v:
                e += 1
    for s in S:
        if s in seen:
            continue
        comp = []
        st = [s]
        seen.add(s)
        while st:
            x = st.pop(); comp.append(x)
            for y in adj[x]:
                if y in Sset and y not in seen:
                    seen.add(y); st.append(y)
        cs = 0
        for u in comp:
            for v in adj[u]:
                if v in Sset and u < v:
                    cs += 1
        if cs > len(comp):
            return False
    return True


def part4(n, ks, p):
    edges = list(itertools.combinations(range(n), 2))
    m = len(edges)
    res = {}
    for k in ks:
        expN_k = 0.0; expN_k1 = 0.0; exp_Gsum = 0.0
        exp_pairs = 0.0
        exp_pairs_deg = {0: 0.0, 1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0}
        for mask in range(1 << m):
            adj = [set() for _ in range(n)]
            for i, (u, v) in enumerate(edges):
                if mask >> i & 1:
                    adj[u].add(v); adj[v].add(u)
            w = p ** binom(mask) * (1 - p) ** (m - binom(mask))
            for A in itertools.combinations(range(n), k):
                if is_pf(n, adj, A):
                    expN_k += w
                    if k + 1 <= n:
                        for w2 in range(n):
                            if w2 not in A:
                                if is_pf(n, adj, list(A) + [w2]):
                                    exp_Gsum += w
                    for v in range(n):
                        if v not in A:
                            d = sum(1 for u in adj[v] if u in A)
                            ok = is_pf(n, adj, list(A) + [v])
                            exp_pairs += w
                            exp_pairs_deg[d] = exp_pairs_deg.get(d, 0.0) + w
            if k + 1 <= n:
                for A in itertools.combinations(range(n), k + 1):
                    if is_pf(n, adj, A):
                        expN_k1 += w
        res[k] = {
            'EN_k': expN_k, 'EN_k1': expN_k1,
            'E_Gsum': exp_Gsum, 'k+1 times EN_k1': (k + 1) * expN_k1,
            'E_pairs': exp_pairs, 'E_pairs_deg': dict(exp_pairs_deg),
        }
    return res


if __name__ == '__main__':
    print('=== part1: locked constants ===')
    for kk, vv in part1().items():
        print(' ', kk, '=', vv)
    print('=== part2: n=26 rigorous cap ===')
    for kk, vv in part2(26, 3.0, 22).items():
        print(' ', kk, '=', vv)
    print('=== part4: exact marginal law + extension identity (n=4..5) ===')
    for n in (4, 5):
        p = sp.Rational(3, n)
        for k in (2, 3):
            if k + 1 > n:
                continue
            r = part4(n, [k], p)[k]
            print(' n=%d k=%d  E[N_k]=%s  (k+1)E[N_{k+1}]=%s  E[Gsum]=%s' %
                  (n, k, sp.nsimplify(r['EN_k']), sp.nsimplify(r['k+1 times EN_k1']),
                   sp.nsimplify(r['E_Gsum'])))
            tot = r['E_pairs']
            marg = {j: sp.nsimplify(v / tot) for j, v in r['E_pairs_deg'].items() if v != 0}
            pred = {j: sp.simplify(sp.binomial(k, j) * p ** j * (1 - p) ** (k - j))
                    for j in marg}
            print('      P(deg_A(v)=j) empirical:', marg)
            print('      predicted Binom(k,p)   :', pred)
            print('      maximize|diff| =', max(abs(float(marg[j] - pred[j])) for j in marg))

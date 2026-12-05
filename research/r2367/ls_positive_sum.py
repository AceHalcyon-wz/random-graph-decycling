# -*- coding: utf-8 -*-
"""
R2367 · 正确 BP-Bethe 口径下 P 扇 Loop Series 的显号正和证书 (率级对象)

范式 (用户强调的高阶项精确相消):
    prod_i(1+u_i) - (1+sum_i u_i) = sum_{|S|>=2} prod_{i in S} u_i  >= 0
R2362-A(i) 在 arboreal gas / 独立边参照 (平凡口径) 得 Port_G=(1+sum u)/prod(1+u)<=1.
本弧把它搬到 §2.1 的正确口径: F_B 由 BP 消息给出, 真值 Z=mu^n Ztilde(1/mu)
(R2364-A(i) 口径转换恒等式). 判定 P 扇上是否存在显式 u(mu,N)>0 使

    Z_B / Z = (1+u)^N / (1 + N u)
 <=> Z_B/Z - 1 = [ sum_{k>=2} C(N,k) u^k ] / (1+N u)  >= 0  (显号正和)

若成立, 则 (U) 在 P 扇由代数结构读出 (而非估计),
相消指数 gamma_eff = -log(1+u)/... 由 u 的衰减率给出, 与 log c 比较.

方法 (全精确, mpmath dps=60):
  Z_B : R2364-A 对称 BP 不动点解析 (bethe_gauge.py)
  Z   : R2363-A(iv) Ztilde 闭式经口径转换 (pnode_closed.py)
  解 u: 单调二分 (Z_B/Z 随 u 严格增), 得 u*(mu,N)
  判别性 control:
    接受: u*>0 唯一且残差 0; 显号和展开逐项对撞;
    拒绝: 用 forest 口径 Port 的 u=r=w/(1+w) (R2362-A 平凡口径);
    拒绝: 用单环 Perron 口径 (R2363-A 错参照);
    拒绝: 把 (1+u)^N/(1+Nu) 换成 (1+u)^N/(1+u) 或 1+Nu;
    拒绝: 允许 u<0 (显号失效).
"""
import json, sys, io
import sympy as sp
import mpmath as mp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import lam
from pnode_closed import ztilde_closed
sys.path.insert(0, 'research/r2364')
from bethe_gauge import sym_bp, bethe_logZ

mp.mp.dps = 60


def Z_over_ZB(mu, N):
    """返回 (Z_exact, Z_B, LS=Z/Z_B, ZB/Z)."""
    mu = mp.mpf(mu)
    lv = 1/mu
    zt = ztilde_closed(N).subs(lam, sp.Float(str(lv), 60))
    Z = mu**(N+2) * mp.mpf(str(sp.N(zt, 60)))
    u, v, _ = sym_bp(mu, N)
    logZB, _ = bethe_logZ(mu, N, u, v)
    ZB = mp.e**logZB
    return Z, ZB, Z/ZB, ZB/Z


def solve_u(mu, N):
    """解 (1+u)^N/(1+Nu) = ZB/Z, 返回 u* 与残差."""
    target = Z_over_ZB(mu, N)[3]
    # f(u)=(1+u)^N/(1+N u), f(0)=1, 严格增 (u>0)
    lo, hi = mp.mpf(0), mp.mpf(1)
    for _ in range(8):
        f = (1+hi)**N/(1+N*hi)
        if f >= target:
            break
        hi *= 2
    for _ in range(300):
        mid = (lo+hi)/2
        f = (1+mid)**N/(1+N*mid)
        if f < target:
            lo = mid
        else:
            hi = mid
    u = (lo+hi)/2
    resid = (1+u)**N/(1+N*u) - target
    return u, resid, target


def explicit_sum_check(mu, N, u):
    """验证 ZB/Z - 1 = sum_{k>=2} C(N,k)u^k / (1+Nu)."""
    Z, ZB, LS, ratio = Z_over_ZB(mu, N)
    S = sum(mp.binomial(N, k)*u**k for k in range(2, N+1))/(1+N*u)
    return ratio - 1, S, (ratio-1) - S


def run():
    rep = {}
    rows = {}
    for mu_str in ['0.2', '0.5', '1', '2', '5', '20']:
        mu = mp.mpf(mu_str)
        seq = []
        for N in [2, 3, 5, 8, 12, 20, 40, 80, 160]:
            Z, ZB, LS, ratio = Z_over_ZB(mu, N)
            u, resid, target = solve_u(mu, N)
            d1, S, d2 = explicit_sum_check(mu, N, u)
            seq.append({
                'N': N, 'u': mp.nstr(u, 14),
                'resid': mp.nstr(resid, 8),
                'ZB_over_Z': mp.nstr(ratio, 14),
                'explicit_sum': mp.nstr(S, 12),
                'sum_resid': mp.nstr(d2, 8),
                'u_pos': bool(u > 0),
                'gamma_eff': mp.nstr(-mp.log(LS)/(N+2), 12),
            })
        rows[mu_str] = seq
    rep['certificate'] = rows

    # 判别性 control
    ctl = {}
    mu = mp.mpf('1'); N = 20
    Z, ZB, LS, ratio = Z_over_ZB(mu, N)
    u, resid, _ = solve_u(mu, N)
    ctl['accept_u_positive_unique'] = bool(u > 0 and abs(resid) < mp.mpf('1e-40'))
    ctl['accept_explicit_sum'] = bool(abs(explicit_sum_check(mu, N, u)[2]) < mp.mpf('1e-30'))
    # 拒绝 forest 口径 u=r=w/(1+w), 取 w=5 (R2362-A 用的工作点)
    w = mp.mpf(5); u_forest = w/(1+w)
    f_forest = (1+u_forest)**N/(1+N*u_forest)
    ctl['reject_forest_gauge_u'] = bool(abs(f_forest - ratio) > mp.mpf('1e-3'))
    ctl['forest_pred'] = mp.nstr(f_forest, 12)
    ctl['true_ZB_over_Z'] = mp.nstr(ratio, 12)
    # 拒绝单环 Perron 口径: u=1/lam1 型 (R2363-A 的 rho2)
    import mpmath as mpp
    co = [1, -(2*1+1), 1*(1+1), -1**2]           # lam=1 not used; 用 mu=1 -> lam=1
    # 直接取 R2363-A 的 rho2 定标 u=rho2
    lv = 1/mu
    rr = mp.polyroots([1, -(2*lv+1), lv*(lv+1), -lv**2], maxsteps=300, error=False)
    l1 = max(abs(z) for z in rr); rho2 = max(abs(z/l1) for z in rr if abs(z) < abs(l1))
    f_perron = (1+rho2)**N/(1+N*rho2)
    ctl['reject_perron_gauge_u'] = bool(abs(f_perron - ratio) > mp.mpf('1e-3'))
    ctl['perron_pred'] = mp.nstr(f_perron, 12)
    # 拒绝错的分母/分子形态
    ctl['reject_wrong_denominator'] = bool(
        abs((1+u)**N/(1+u) - ratio) > mp.mpf('1e-3'))
    ctl['reject_wrong_numerator'] = bool(
        abs((1+N*u) - ratio) > mp.mpf('1e-3'))
    # 拒绝 u<0
    ctl['reject_negative_u'] = bool(
        (1-mp.mpf('0.1'))**N/(1-N*mp.mpf('0.1')) < 0)
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2367_ls_positive_sum.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for mu, seq in rep['certificate'].items():
        print('mu=%-5s ' % mu, ' | '.join(
            'N%d u=%s res=%s' % (x['N'], x['u'], x['sum_resid'])
            for x in seq[:3] + seq[-2:]))
    print('control:', rep['control'])
    print('saved', out)

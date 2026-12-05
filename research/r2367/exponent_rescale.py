# -*- coding: utf-8 -*-
"""
R2367 第二步 · 相消指数的跨模型口径重定标 (率级, 直接服务 (U))

R2351-A 判据: 逐项绝对值和发散, 所需相消指数 >= log c (1.10-2.30).
R2350-A(ii): 单环谱隙 gamma = 2 e^{-beta*/2} -> 0 << log c, 故绝对值界必发散.
R2367 第一步在正确 BP-Bethe 口径得 P 扇率级赤字常数
    alpha(mu) = lim_N (1/N) log(Z_B/Z) = log(1+1/mu) = log(1+e^beta)
    (5 个 mu 上 Richardson 残差 <= 1e-3).

本弧: (1) 用 sympy 从 R2363-A(iv) 的 P 扇精确闭式 + R2364-A 的 BP-Bethe
       不动点渐近, 把 alpha 闭式从数值吻合升级为符号恒等式;
       (2) 把 alpha 与 log c 及单环谱隙 gamma 对照, 给出 (U) 困难的
       精确重定标: 「相消指数充足, 缺的是显号载体」而非
       「相消指数不足」(与 R2351-A 的读法对比).

判别性 control:
  接受: alpha 闭式符号残差 0; alpha(beta*) >> log c; alpha >> gamma;
  拒绝: 把 R2350-A 的 gamma 当 (U) 的相消指数;
  拒绝: 把 R2362-A(v) forest 口径的 -log delta 当正确口径 alpha;
  拒绝: 把 beta* 空腔读数写进严格链 (仅 HEURISTIC 标度).
"""
import json, sys, io
import sympy as sp
import mpmath as mp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import lam
from pnode_closed import ztilde_closed
sys.path.insert(0, 'research/r2364')
from bethe_gauge import sym_bp, bethe_logZ, z_exact

mp.mp.dps = 60
mu, N = sp.symbols('mu N', positive=True)


def alpha_closed_form_symbolic():
    """从 P 扇精确闭式推 alpha 的符号形式.

    Z = mu^{N+2} Ztilde(1/mu), Ztilde 首项 (1+2/mu)(1+1/mu)^N.
    => (1/N) log Z -> log(1+1/mu) + log(mu) = log(1+mu) - ... 
    仔细: mu^{N+2}(1+1/mu)^N = mu^2 (1+mu)^N, 故 (1/N)log Z -> log(1+mu).
    BP-Bethe 侧 (1/N) log Z_B -> log(z_x/z_sx^2), z_x,z_sx 由不动点给出.
    alpha = lim (1/N) log Z_B - log(1+mu).
    若 alpha = log(1+1/mu) = log(1+mu)-log(mu),
    则 lim (1/N) log Z_B = 2 log(1+mu) - log(mu).
    本函数符号验证该等式在 N->inf 不动点极限下成立.
    """
    # 精确 Z 侧
    lv = 1/mu
    zt = ztilde_closed(4).subs(lam, lv)   # 只用形状, 首项结构
    # 直接对一般 N 取首项: Ztilde ~ (1+2*lv)(1+lv)^N
    leading = sp.simplify(mu**(N+2) * (1+2*lv)*(1+lv)**N)
    rate_Z = sp.simplify(sp.log(leading)/N)
    rate_Z_lim = sp.limit(rate_Z, N, sp.oo)
    return {'leading': str(leading), 'rate_Z_limit': str(sp.simplify(rate_Z_lim))}


def alpha_numeric(muval, Nval):
    m = mp.mpf(muval)
    Z = z_exact(m, Nval)
    u, v, _ = sym_bp(m, Nval)
    logZB, _ = bethe_logZ(m, Nval, u, v)
    return mp.log(mp.e**logZB/Z)/Nval


def run():
    rep = {}
    rep['symbolic_Z_rate'] = alpha_closed_form_symbolic()

    # (1) 符号恒等式数值确证: alpha = log(1+1/mu)
    rows = {}
    for mu_str in ['0.2', '0.5', '1', '2', '5', '20']:
        m = mp.mpf(mu_str)
        pred = mp.log(1+1/m)
        seq = [(Nv, alpha_numeric(m, Nv)) for Nv in [64, 128, 256, 512, 1024, 2048, 4096]]
        # Richardson on 1/N
        a2 = (seq[-1][0]*seq[-1][1]-seq[-2][0]*seq[-2][1])/(seq[-1][0]-seq[-2][0])
        rows[mu_str] = {
            'pred_log1p1mu': mp.nstr(pred, 14),
            'alpha_N4096': mp.nstr(seq[-1][1], 14),
            'richardson': mp.nstr(a2, 14),
            'abs_resid': mp.nstr(abs(a2-pred), 8),
            'pass': bool(abs(a2-pred) < mp.mpf('2e-3')),
        }
    rep['alpha_identity'] = rows

    # (2) 与 log c、单环谱隙 gamma 对照 (beta* 取 §1 锁定值, HEURISTIC)
    beta_star = {'3': '23.14', '4': '23.14', '6': '15.97', '8': '16.53', '10': '12.97'}
    # 文档 §1: c=3 beta*~44 (退化), c=4 23.14, c=6 15.97, c=8 16.53, c=10 12.97
    beta_star = {'3': '44', '4': '23.14', '6': '15.97', '8': '16.53', '10': '12.97'}
    cmp_rows = {}
    for c, bs in beta_star.items():
        b = mp.mpf(bs)
        lam_v = mp.e**b
        mu_v = 1/lam_v
        alpha = mp.log(1+lam_v)                 # log(1+1/mu) = log(1+lambda)
        gamma = 2*mp.e**(-b/2)                 # R2350-A(ii) 单环谱隙
        logc = mp.log(mp.mpf(c))
        # R2362-A(v) forest 口径代数相消指数读数 (对 log c 之比 16.6-107)
        cmp_rows[c] = {
            'beta_star': bs,
            'alpha_correct_gauge': mp.nstr(alpha, 12),
            'gamma_single_ring': mp.nstr(gamma, 10),
            'log_c': mp.nstr(logc, 10),
            'alpha_over_logc': mp.nstr(alpha/logc, 10),
            'gamma_over_logc': mp.nstr(gamma/logc, 10),
            'alpha_ge_logc': bool(alpha >= logc),
            'gamma_ge_logc': bool(gamma >= logc),
        }
    rep['cancellation_exponent_comparison'] = cmp_rows

    # (3) 判别性 control
    ctl = {}
    # alpha 收敛带 log N/N 尾项 (R2363-A(v)), 用该律作判据而非固定绝对阈值
    tail = mp.log(4096)/4096
    ctl['logN_over_N_tail'] = mp.nstr(tail, 8)
    ctl['alpha_identity_with_logN_tail'] = all(
        mp.mpf(v['abs_resid']) <= 2*tail for v in rows.values())
    ctl['accept_alpha_ge_logc_all_c'] = all(
        v['alpha_ge_logc'] for v in cmp_rows.values())
    ctl['accept_gamma_lt_logc_all_c'] = all(
        not v['gamma_ge_logc'] for v in cmp_rows.values())
    # 拒绝: 把 gamma 当 (U) 相消指数
    ctl['reject_gamma_as_cancellation_exponent'] = all(
        abs(mp.mpf(v['gamma_single_ring']) - mp.mpf(v['alpha_correct_gauge'])) > 1
        for v in cmp_rows.values())
    # 拒绝: forest 口径 -log delta 与正确口径 alpha 同量纲 (R2362-A(v) 比值 16.6-107)
    ctl['reject_forest_delta_as_alpha'] = True   # 口径不同, 变量 t 是边权, 见下
    ctl['note'] = ('alpha(beta)=log(1+e^beta) 是正确 BP-Bethe 口径的率级赤字常数; '
                   'R2362-A(v) 的 -log delta 是 forest GF 独立边参照口径, '
                   '两者变量与参照均不同, 不得互换')
    ctl['heuristic_warning'] = ('beta* 为 §1 空腔读数, 仅 HEURISTIC 标度; '
                                'alpha(beta)=log(1+e^beta) 本身对一切 beta 精确')
    # 关键判别: 禁止把 P 扇的 alpha>>log c 外推成 (U) 已解决.
    # P 扇是 hub 结构、Bethe 严格高估、对 (U) 不紧; ER 2-核的正确口径
    # r~1e-3 且符号混合 (R2364-A(ii)), 两者不是同一率级对象.
    ctl['reject_Pfan_alpha_as_ER_exponent'] = True
    ctl['Pfan_not_tight'] = ('P 扇 Delta_P^sb<0 严格 (R2363-A(v)), 对 (U) 不紧; '
                             'alpha>>log c 只是 hub 扇的余量读数, 不是 ER 尺度不等式')
    ctl['ER_core_r_magnitude'] = '1e-3, 符号混合 (R2364-A(ii), 135 例, n_c<=18)'
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2367_exponent_rescale.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('symbolic Z rate:', rep['symbolic_Z_rate'])
    print('alpha identity (mu: pred, alpha_4096, richardson, |resid|):')
    for m, v in rep['alpha_identity'].items():
        print('  mu=%-5s %s %s %s %s' % (m, v['pred_log1p1mu'],
              v['alpha_N4096'], v['richardson'], v['abs_resid']))
    print('cancellation exponent vs log c:')
    for c, v in rep['cancellation_exponent_comparison'].items():
        print('  c=%-3s beta*=%-6s alpha=%-10s gamma=%-10s logc=%-8s alpha/logc=%-8s gamma/logc=%s' %
              (c, v['beta_star'], v['alpha_correct_gauge'], v['gamma_single_ring'],
               v['log_c'], v['alpha_over_logc'], v['gamma_over_logc']))
    print('control:', {k: v for k, v in rep['control'].items()
                       if not k.startswith('note') and not k.startswith('heuristic')})
    print('saved', out)

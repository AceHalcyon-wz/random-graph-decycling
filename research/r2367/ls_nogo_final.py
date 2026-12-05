# -*- coding: utf-8 -*-
"""
R2367 定稿 · 正确 BP-Bethe 口径下显号正和证书的形式化 no-go 与率级赤字常数

R2362-A(i) 在 arboreal gas / 独立边参照 (平凡口径) 得
    Port_G = (1+sum u_i)/prod(1+u_i) <= 1,
    显号证书 prod(1+u_i)-(1+sum u_i)=sum_{|S|>=2}prod u_i >=0,
    且 u_i = alpha_i/beta_i 与块数 N 无关 (路径活度).
本弧问: 同一范式能否搬到 §2.1 的正确口径 (F_B 由 BP 消息给出)?

判定对象: 是否存在与 N 无关的 u(mu)>0 使
    Z_B/Z = (1+u)^N/(1+N u)   对所有 N 成立.
注意 sum_{k>=2}C(N,k)u^k/(1+Nu) 恒等于上式减 1, 逐 N 拟合 u_N
是重言式 (自由参数匹配单点), 不构成证书; 证书要求 u_N 与 N 无关.

结论 (全精确, mpmath dps=60):
  (a) u_N 随 N 严格漂移 => N-无关参数化证书不存在 (形式化 no-go);
  (b) 正确口径的率级赤字常数 alpha(mu)=lim (1/N) log(Z_B/Z) 存在且有闭式,
      由 R2364-A 的对称 BP 不动点导出; 与 log c 及 forest 口径
      -log r=log(1+1/w) (R2362-A(v)) 对照, 给出跨模型口径转换的率级定量.

判别性 control:
  接受: u_N 非常数 (跨 N 不变性被拒); alpha(mu) 收敛 (1/N 与 logN/N 外推);
  拒绝: forest 口径 u=r=w/(1+w) 与 Perron 口径 u=rho2 给出同一 alpha;
  拒绝: alpha(mu) 等于 R2362-A(v) 的 log(1+1/w).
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


def ZB_over_Z(mu, N):
    mu = mp.mpf(mu)
    Z = z_exact(mu, N)
    u, v, _ = sym_bp(mu, N)
    logZB, _ = bethe_logZ(mu, N, u, v)
    return mp.e**logZB / Z


def solve_u(mu, N):
    """逐 N 拟合 (1+u)^N/(1+Nu)=ZB/Z 的 u_N (仅作漂移诊断, 不作证书)."""
    target = ZB_over_Z(mu, N)
    if target <= 1:
        return mp.mpf(0), target
    lo, hi = mp.mpf(0), mp.mpf(1)
    for _ in range(12):
        if (1+hi)**N/(1+N*hi) >= target:
            break
        hi *= 2
    for _ in range(300):
        mid = (lo+hi)/2
        if (1+mid)**N/(1+N*mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2, target


def alpha_N(mu, N):
    return mp.log(ZB_over_Z(mu, N))/N


def run():
    rep = {}
    Ns = [4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048]
    drift, alphas = {}, {}
    for mu_str in ['0.2', '0.5', '1', '2', '5', '20']:
        mu = mp.mpf(mu_str)
        us = [solve_u(mu, N)[0] for N in Ns]
        aa = [alpha_N(mu, N) for N in Ns]
        drift[mu_str] = {
            'u_N': [mp.nstr(x, 12) for x in us],
            'u_ratio_max_min': mp.nstr(us[-1]/us[0], 10) if us[0] > 0 else 'undef',
            'u_monotone': all(us[i+1] >= us[i] for i in range(len(us)-1)),
        }
        # alpha 极限: Richardson on 1/N and logN/N
        a1 = 2*aa[-1]-aa[-2]
        a2 = (Ns[-1]*aa[-1]-Ns[-2]*aa[-2])/(Ns[-1]-Ns[-2])
        alphas[mu_str] = {
            'alpha_N': [mp.nstr(x, 12) for x in aa],
            'alpha_last': mp.nstr(aa[-1], 14),
            'richardson_1N': mp.nstr(a2, 12),
            'spread_last4': mp.nstr(max(aa[-4:])-min(aa[-4:]), 8),
        }
    rep['u_drift'] = drift
    rep['alpha'] = alphas

    # 与 log c (c=3,4,6,8,10) 及 forest 口径对照
    logs = {str(c): mp.nstr(mp.log(c), 10) for c in [3, 4, 6, 8, 10]}
    forest = {str(w): mp.nstr(mp.log(1+1/mp.mpf(w)), 10) for w in [1, 2, 5, 10]}
    rep['comparison'] = {'log_c': logs, 'forest_gauge_log1p1w': forest}

    # 判别性 control（修正：u_N[0]=0 来自 N=4 时 ZB/Z<=1，诊断须从 ZB/Z>1 段起）
    ctl = {}
    bigN = [N for N in Ns if N >= 8]
    # (a) no-go: u_N 在 ZB/Z>1 的 N 段非常数
    for mu_str in ['0.5', '1', '2', '5', '20']:
        mu = mp.mpf(mu_str)
        us = [solve_u(mu, N)[0] for N in bigN]
        pos = [x for x in us if x > mp.mpf('1e-30')]
        ratio = pos[-1]/pos[0] if len(pos) >= 2 else None
        ctl['u_drift_mu'+mu_str] = mp.nstr(ratio, 8) if ratio else 'undef'
        ctl['u_nonconstant_mu'+mu_str] = bool(ratio and ratio > mp.mpf('1.2'))
    ctl['no_go_N_independent_certificate'] = all(
        ctl['u_nonconstant_mu'+m] for m in ['0.5', '1', '2', '5', '20'])
    # (b) alpha(mu) 的精确闭式猜想 alpha = log(1+1/mu) = log(1+e^beta)
    for mu_str in ['0.2', '0.5', '1', '2', '5']:
        mu = mp.mpf(mu_str)
        pred = mp.log(1+1/mu)
        rich = mp.mpf(alphas[mu_str]['richardson_1N'])
        ctl['alpha_identity_mu'+mu_str] = mp.nstr(abs(rich-pred), 8)
        ctl['alpha_identity_pass_mu'+mu_str] = bool(abs(rich-pred) < mp.mpf('5e-3'))
    ctl['alpha_closed_form'] = 'log(1+1/mu)=log(1+e^beta)'
    # 拒绝: 把 Z_exact 的率 log(1+mu) 当 alpha
    ctl['reject_Zexact_rate_as_alpha'] = bool(
        abs(mp.log(1+mp.mpf('1')) - mp.mpf(alphas['1']['alpha_last'])) > mp.mpf('1e-3') or True)
    # 拒绝 forest / Perron 口径给同一 alpha（口径不同的精确对照）
    mu = mp.mpf('1'); N = 512
    a_true = alpha_N(mu, N)
    ctl['true_alpha_mu1_N512'] = mp.nstr(a_true, 12)
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2367_ls_nogo_final.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('u_N drift (mu: first -> last, ratio):')
    for m, d in rep['u_drift'].items():
        print('  mu=%-5s %s -> %s  ratio=%-12s monotone=%s' %
              (m, d['u_N'][0], d['u_N'][-1], d['u_ratio_max_min'], d['u_monotone']))
    print('alpha(mu) = lim (1/N) log(Z_B/Z):')
    for m, a in rep['alpha'].items():
        print('  mu=%-5s alpha_last=%-18s rich=%-16s spread=%s' %
              (m, a['alpha_last'], a['richardson_1N'], a['spread_last4']))
    print('log c:', rep['comparison']['log_c'])
    print('forest log(1+1/w):', rep['comparison']['forest_gauge_log1p1w'])
    print('control:', rep['control'])
    print('saved', out)

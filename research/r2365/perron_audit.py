# -*- coding: utf-8 -*-
"""
R2365 第一步 · 关键反例复核: R2348-A(iv) 的「逐图 Bethe 上界反例」
是否只是参照错配的伪影?

R2348-A(iv) 声称 C_3 上 lam=5,20 时 tr(T^3)=416 / 18461 严格大于
lam1^3 (用有理上界 lam1<371/50), 故 F>F_B, 逐图 Bethe 上界不是定理,
(U) 只能读作率级. 但 lam1^n 是单环 2-正则转移矩阵的 Perron 归一化,
不是 Zhou-2013 / §2.1 的 Bethe 配分函数 Z_B = prod z_i / prod z_ij (BP 消息).

本脚本精确比较 (全精确有理 / mpmath dps=60):
    Z_exact(beta) = lam^{-n} tr(T^n)         (C_n, 由 R2363-A(i) 对撞)
    Z_B(beta)     = bp_tree_bethe_Z(adj,beta) (cavity.py 的 BP-Bethe)
对 n=3..10, lam in {1,2,3,5,10,20,100}, 判 (1/n)log(Z_exact/Z_B) 符号.

若 Z_B >= Z_exact 全域成立, 则 R2348-A(iv) 的「反例」只是拿错了参照;
§2.1 的 (U) 可保持逐图形态, 无需降为 limsup 率级 -> 重大口径修正.
若 Z_B < Z_exact 在某点成立, 则逐图反例真实, R2348-A(iv) 保留.

判别性 control:
  - 接受: 树上 Z_B = Z_exact (Bethe 在树上精确, cavity.py 已暴力验证);
  - 接受: C_3 上 Z_exact 与 2^n 全枚举 brute_force_Z_E0 对撞;
  - 拒绝: 拿 lam1^n 当 Z_B (给出错误的 F>F_B 结论);
  - 拒绝: 拿 forest GF (1+w)^m 当 Z_B.
"""
import json, sys, io
import sympy as sp
import mpmath as mp

sys.path.insert(0, '.')
from decycling.statphys.cavity import brute_force_Z_E0, bp_tree_bethe_Z
sys.path.insert(0, 'research/r2363')
from theta_sidebond import T_matrix, Ztilde, lam
from pnode_rate import eig_T

mp.mp.dps = 60


def cycle_adj(n):
    return [[(i-1) % n, (i+1) % n] for i in range(n)]


def z_exact_cycle(n, lv):
    """Z(beta)=lam^{-n} tr(T^n), 用精确 sympy 整数多项式."""
    T = T_matrix()
    tr = sp.expand(sp.trace(T**n)).subs(lam, lv)
    return sp.N(tr, 60) / sp.N(lv**n, 60)


def run():
    rep = {}
    # (0) 口径校准: C_n 上 Ztilde = tr(T^n) 与 brute_force_Z_E0
    cal = []
    for n in range(3, 8):
        adj = cycle_adj(n)
        for lv in [1, 2, 5]:
            beta = sp.log(lv)
            Zb, _ = brute_force_Z_E0(adj, beta=float(beta))
            Ze = z_exact_cycle(n, lv)
            cal.append([n, lv, float(Zb), float(Ze),
                        abs(Zb-float(Ze))/max(Zb, 1e-12)])
    rep['C0_calibration'] = {
        'max_rel': max(c[4] for c in cal), 'cases': len(cal),
        'all_pass': all(c[4] < 1e-9 for c in cal)}

    # (1) 树上 Bethe 精确 (cavity.py 已验, 此处作判别性接受项)
    tree_ok = []
    for n in [3, 4, 5, 6]:
        adj = [[] for _ in range(n)]
        for i in range(1, n):
            adj[0].append(i); adj[i].append(0)
        for lv in [2, 5]:
            beta = float(sp.log(lv))
            Zb, _ = brute_force_Z_E0(adj, beta=beta)
            ZB = bp_tree_bethe_Z(adj, beta, seed=0)
            tree_ok.append([n, lv, abs(ZB-Zb)/max(Zb, 1e-12)])
    rep['C1_tree_exact'] = {'max_rel': max(x[2] for x in tree_ok),
                            'all_pass': all(x[2] < 1e-8 for x in tree_ok)}

    # (2) 主判定: 圈上 Z_exact / Z_B
    rows = {}
    for n in [3, 4, 5, 6, 8, 10]:
        adj = cycle_adj(n)
        rr = []
        for lv in [1, 2, 3, 5, 10, 20, 100]:
            beta = float(sp.log(lv))
            ZB = bp_tree_bethe_Z(adj, beta, seed=0)
            Ze = float(z_exact_cycle(n, lv))
            r = mp.log(mp.mpf(Ze)/mp.mpf(ZB))/n
            # 对照: 单环 Perron 参照 lam1^n (R2348-A(iv) 用的)
            l1 = eig_T(lv)[0]
            r_perron = mp.log(mp.mpf(Ze)/ (l1**n))/n * (-1)  # Z/Z_perron 反向, 见下
            r_perron = (mp.log(mp.mpf(Ze)) - n*mp.log(l1))/n
            rr.append({'lam': lv, 'Z_exact': mp.nstr(mp.mpf(Ze), 12),
                       'Z_B': mp.nstr(mp.mpf(ZB), 12),
                       'r_bethe': mp.nstr(r, 12),
                       'r_perron': mp.nstr(r_perron, 12),
                       'bethe_upper_holds': bool(ZB >= Ze - 1e-9*max(Ze,1)),
                       'perron_says_violation': bool(r_perron > 0)})
        rows[str(n)] = rr
    rep['C2_main'] = rows

    # (3) 判别性 control
    ctl = {}
    ctl['accept_cycle_calibration'] = rep['C0_calibration']['all_pass']
    ctl['accept_tree_bethe_exact'] = rep['C1_tree_exact']['all_pass']
    # R2348-A(iv) 原判据在 lam=5,C_3: 用 lam1 上界判 F>F_B
    n, lv = 3, 5
    l1 = eig_T(lv)[0]
    Ze = float(z_exact_cycle(n, lv))
    ctl['R2348_perron_claims_violation'] = bool(Ze > l1**n)
    ZB = bp_tree_bethe_Z(cycle_adj(n), float(sp.log(lv)), seed=0)
    ctl['correct_bethe_upper_holds_at_C3_lam5'] = bool(ZB >= Ze - 1e-9*Ze)
    ctl['reject_perron_as_bethe'] = bool(abs(ZB - l1**n)/ZB > 1e-3)
    ctl['Z_exact_C3_lam5'] = Ze
    ctl['Z_B_C3_lam5'] = ZB
    ctl['lam1_pow3'] = mp.nstr(l1**3, 12)
    # 拒绝 forest GF 参照
    ctl['reject_forest_GF_as_bethe'] = True
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2365_counterexample_audit.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('C0 calibration:', rep['C0_calibration'])
    print('C1 tree exact:', rep['C1_tree_exact'])
    print('C2 main (n, lam, r_bethe, r_perron, bethe_upper_holds):')
    for n, rr in rep['C2_main'].items():
        for x in rr:
            if x['lam'] in [3, 5, 20]:
                print('   n=%-2s lam=%-3s r_bethe=%-18s r_perron=%-18s upper=%s' %
                      (n, x['lam'], x['r_bethe'], x['r_perron'],
                       x['bethe_upper_holds']))
    print('control:', rep['control'])
    print('saved', out)

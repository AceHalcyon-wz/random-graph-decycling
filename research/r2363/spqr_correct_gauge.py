# -*- coding: utf-8 -*-
"""
R2363 第九步 · 正确口径下的 SPQR P 结点复合律 (精确代数引理, 无浮点)

R2362-A(iv) 在 arboreal gas / 独立边参照口径证 forest 侧 Delta_P <= 0;
但 (U) 定义在 R2348-A 的 1-定向 site-bond / Bethe 自由能口径,
两者相隔根化税 (R2362-A 审稿硬伤其一). 本条把 P 结点复合律
迁移到正确口径, 并给出严格 (而非 <=) 的率级结论.

引理 L1 (Perron 比较, 精确):
  T 的非零特征多项式 q(z)=z^3-(2l+1)z^2+l(l+1)z-l^2.
  q(1+l) = -l^2 < 0  (sympy 精确残差 0).
  q 首一三次、T 本原 (R2350-A(i)) => lam1 是 q 的最大实根且
  q(z)>0 for z>lam1, 故 lam1 > 1+l 对一切 l>0 严格成立.

引理 L2 (P 扇率, 精确闭式 pnode_closed.py 已对撞 8/8):
  Ztilde_{Theta_N(2^N)} = (1+2l)(1+l)^N + 2N l^2 (1+l)^{N-1}
        + l^2 + 3N l^3 + N(N-1) l^4
  => (1/n) log Ztilde -> log(1+l),  n=N+2.
  LS^sb_N = Ztilde / lam1^n  =>  lim (1/n) log LS^sb_N
        = log((1+l)/lam1) < 0.

推论 (正确口径 P 结点复合律):
  Delta_P^sb = log LS^sb_N - sum_i log LS^sb_{P_i} = log LS^sb_N < 0
  (单块 P_i 是长度-2 树路径, LS=1), 且率级严格负.
  => (U) 的带号环修正赤字在 1-定向 site-bond / Bethe 口径下
     仍全部局域到 3-连通 R 结点 (GAP-89 的 (U) 侧镜像),
     S/P 扇严格不紧; 这消掉 R2362-A 口径错配对 S/P 扇的部分.

平凡性声明: 本条不闭合 (U), 因为 P 扇有余量; 它只把
  R2362-A(iv) 的 S/P 扇结论从 forest 口径搬到 (U) 定义口径,
  并给出根化税的率级显式 (pnode_closed.py G3).

判别性 control:
  接受 L1/L2; 拒绝 lam1=1+l / lam1<1+l / forest Port 代替 site-bond LS /
  把 Delta_P^sb 读成 >=0 / 把有限 N 的 1/N Richardson 当极限 (log N/N 律).
"""
import json, sys, io
import sympy as sp
import mpmath as mp

sys.path.insert(0, 'research/r2363')
from pnode_closed import ztilde_closed
from theta_sidebond import lam
from pnode_rate import eig_T

mp.mp.dps = 60
z = sp.symbols('z')


def q(zz, l):
    return zz**3 - (2*l+1)*zz**2 + l*(l+1)*zz - l**2


def run():
    rep = {}

    # ---- L1: q(1+l) = -l^2 精确; lam1 > 1+l ----
    l = sp.symbols('l', positive=True)
    resid = sp.factor(sp.expand(q(1+l, l)))
    L1 = {'q_at_1plusl': str(resid), 'resid_zero': resid == -l**2}
    # 判别性: 数值验证 lam1-(1+l) 的符号与 -q(1+l)/q'(...) 一致
    signs = []
    for lv in [sp.Rational(1,10), sp.Rational(1,2), 1, 2, 3, 5,
               sp.Rational(219,100)*5 if False else 10, 20, 100]:
        lv = sp.nsimplify(lv)
        roots = eig_T(int(lv) if lv.is_Integer else float(lv))
        l1 = roots[0]
        signs.append([str(lv), mp.nstr(l1 - (1+mp.mpf(str(lv))), 12),
                      bool(l1 > 1+mp.mpf(str(lv)))])
    L1['sign_checks'] = signs
    L1['all_strict'] = all(s[2] for s in signs)
    rep['L1_perron_comparison'] = L1

    # ---- L2: 率与收敛尾项 log N / N ----
    L2 = {'cases': []}
    for lv in [2, 3, 5, 10, 20, 50]:
        l1 = eig_T(lv)[0]
        rate_inf = mp.log((1+mp.mpf(lv))/l1)
        seq = []
        for Nv in [10, 20, 50, 100, 500, 2000, 10000]:
            n = Nv + 2
            zt = ztilde_closed(Nv).subs(lam, lv)
            v = mp.mpf(str(sp.N(zt, 60)))
            r = mp.log(v/l1**n)/n
            seq.append([Nv, mp.nstr(r, 14), mp.nstr(r-rate_inf, 10),
                        mp.nstr((r-rate_inf)*Nv/mp.log(Nv), 8)])
        L2['cases'].append({'lam': lv, 'rate_inf': mp.nstr(rate_inf, 14),
                            'seq': seq})
    rep['L2_rate_logN_tail'] = L2

    # ---- 判别性 control ----
    ctl = {}
    ctl['accept_L1_symbolic'] = L1['resid_zero'] and L1['all_strict']
    ctl['reject_lam1_equals_1plusl'] = sp.expand(q(1+l, l)) != 0
    ctl['reject_lam1_less_1plusl'] = L1['all_strict']
    # 拒绝 forest Port 代替 site-bond LS (率不同)
    rate_port = mp.log((1+2*mp.mpf(5))/(1+mp.mpf(5))**2)/2
    rate_sb = mp.log((1+mp.mpf(5))/eig_T(5)[0])
    ctl['reject_forest_Port_as_sitebond'] = abs(rate_port-rate_sb) > mp.mpf('1e-3')
    ctl['rate_Port_w5'] = mp.nstr(rate_port, 12)
    ctl['rate_SB_l5'] = mp.nstr(rate_sb, 12)
    # 拒绝 Delta_P^sb >= 0: 所有率严格负
    ctl['reject_DeltaP_nonnegative'] = all(
        mp.mpf(c['rate_inf']) < 0 for c in L2['cases'])
    # 拒绝 1/N Richardson (伪极限): 用 N=10,20 外推 vs 真极限
    for c in L2['cases'][:3]:
        s = c['seq']
        r1, r2 = mp.mpf(s[0][1]), mp.mpf(s[1][1])
        n1, n2 = s[0][0], s[1][0]
        rich = (n2*r2 - n1*r1)/(n2-n1)
        ctl['reject_1N_Richardson_lam'+str(c['lam'])] = bool(
            abs(rich - mp.mpf(c['rate_inf'])) > mp.mpf('1e-3'))
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_spqr_correct_gauge.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('L1 q(1+lam) =', rep['L1_perron_comparison']['q_at_1plusl'],
          '| all_strict', rep['L1_perron_comparison']['all_strict'])
    print('L1 signs:', rep['L1_perron_comparison']['sign_checks'][:4])
    for c in rep['L2_rate_logN_tail']['cases']:
        print('lam', c['lam'], 'rate_inf', c['rate_inf'],
              'N=10,100,10000:', [c['seq'][i][1] for i in [0,3,6]])
    print('control:', rep['control'])
    print('saved', out)

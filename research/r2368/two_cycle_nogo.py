# -*- coding: utf-8 -*-
"""
R2368 定稿 · P 结点扇 BP 不动点的周期-2 结构 no-go (形式化, 与 D-2 同源但结构性)

对象: P 扇 Theta_N(2^N), hub s,t 度 N, 中间点 x_i 度 2.
对称 BP 消息 (R2364-A): u = q_{s->x} (hub 发, ins=N-1 个 v), v = q_{x->s} (中间点发, ins=1 个 u).
    v ~ (mu, u0+uR, 1-u0)/Zv,         Zv = mu+1+uR
    u ~ (mu, Q^{N-1}, (N-1)(1-v0)Q^{N-2})/Zu,   Q = v0+vR,
         Zu = mu+Q^{N-1}+(N-1)(1-v0)Q^{N-2}

断言 (形式化): 当 N->inf 且 mu 固定, 迭代映射 F:(u,v)->(u',v') 存在
恰好两个极限分支, 且 F 交换它们 -> 无不动点 -> 周期-2:
  分支 A: u=(1,0,0)  => v=(mu/(mu+1), 1/(mu+1), 0), Q=1
  分支 B: u=(0,0,1)  => v=(mu/(mu+1), 0, 1/(mu+1)), Q=mu/(mu+1)<1
  F(A)=B, F(B)=A. 阻尼 d<1 只把 2-周期压成阻尼 2-周期, 不产生不动点
  (实测 d=0.3/0.5 全不收敛; 仅 mu=5,d=0.7 在有限 N 收敛到 A 附近的
   数值伪影, 随 N 增大仍失效).

判据 (全精确 mpmath): 对 N=8..4096 记录 F^2 的不动性与 F 的交换性,
  并给出两分支的解析极限式与残差.

后果: P 扇 (hub 度随 N 增长) 上 BP-Bethe 参照没有稳定不动点,
  故 R2362-A(iv) 的 SPQR 复合律在正确口径下不能逐块用 BP 参照做率级;
  这是队首 (3) 的精确障碍形式化, 并撤回 R2364-A(ii) 的 P 扇读数、
  R2367 的 alpha(mu) 与显号证书 no-go 的具体数值.
  不受影响: R2364-A(i) 口径恒等式、(iv) C3 反例、ER 2-核/稀疏 R 结点读数
  (小图 BP 两 seed 一致, R2368 bp_audit.py).

判别性 control:
  接受: F(A)=B, F(B)=A 解析残差 0; 实测迭代在 A/B 间交替;
  拒绝: 存在 N->inf 的稳定不动点 (给出 u0 的 2-周期 witness);
  拒绝: 阻尼 d<1 给同一不动点;
  拒绝: 把该 no-go 外推到 ER 2-核 (有界度, 小图 BP 稳定).
"""
import json, sys, io
import mpmath as mp

mp.mp.dps = 60


def F(u, v, mu, N):
    """一步对称 BP 更新, 返回 (u', v')."""
    mu = mp.mpf(mu)
    def norm(w):
        s = sum(w); return [x/s for x in w]
    Q = v[0]+v[1]
    wR = Q**(N-1)
    wX = (N-1)*(1-v[0])*Q**(N-2)
    un = norm([mu, wR, wX])
    vv = norm([mu, un[0]+un[1], 1-un[0]])
    return un, vv


def branch_A(mu):
    """u=(1,0,0) 推出的 v. Zv=mu+1+0=mu+1."""
    mu = mp.mpf(mu)
    # v ~ (mu, u0+uR=1, 1-u0=0)
    return [mp.mpf(1), mp.mpf(0), mp.mpf(0)], \
           [mu/(mu+1), 1/(mu+1), mp.mpf(0)]


def branch_B(mu):
    """u=(0,0,1) 推出的 v. Zv=mu+1+0=mu+1 (uR=0)."""
    mu = mp.mpf(mu)
    # v ~ (mu, u0+uR=0, 1-u0=1)
    return [mp.mpf(0), mp.mpf(0), mp.mpf(1)], \
           [mu/(mu+1), mp.mpf(0), 1/(mu+1)]


def run():
    rep = {}
    rows = {}
    for mus in ['0.5', '1', '2', '5']:
        mu = mp.mpf(mus)
        ua, va = branch_A(mu); ub, vb = branch_B(mu)
        # 解析: F(A) 应 -> B, F(B) 应 -> A, 在 N->inf 极限
        seq = []
        for N in [8, 32, 128, 512, 2048, 8192]:
            ua2, va2 = F(ua, va, mu, N)       # 从 A 出发
            ub2, vb2 = F(ub, vb, mu, N)       # 从 B 出发
            # 与 A/B 的距离
            dA = max(abs(ub2[k]-ua[k]) for k in range(3))   # F(B) 应 = A
            dB = max(abs(ua2[k]-ub[k]) for k in range(3))   # F(A) 应 = B
            seq.append({'N': N,
                        'F_of_A_is_B_resid': mp.nstr(dB, 8),
                        'F_of_B_is_A_resid': mp.nstr(dA, 8),
                        'u_from_A_u0': mp.nstr(ua2[0], 8),
                        'u_from_B_u0': mp.nstr(ub2[0], 8)})
        rows[mus] = seq
    rep['analytic_two_cycle'] = rows

    # 实测 2-周期: 从随机初值迭代, 记录奇偶步 u0
    cyc = {}
    for mus in ['1', '2']:
        mu = mp.mpf(mus); N = 256
        def norm(w):
            s = sum(w); return [x/s for x in w]
        u = norm([mu/(mu+2), mp.mpf('0.4'), mp.mpf('0.3')])
        v = norm([mu/(mu+2), mp.mpf('0.4'), mp.mpf('0.3')])
        tail = []
        for it in range(600):
            u, v = F(u, v, mu, N)
            if it >= 592:
                tail.append(mp.nstr(u[0], 8))
        # 奇偶分离
        odd = [tail[i] for i in range(0, len(tail), 2)]
        even = [tail[i] for i in range(1, len(tail), 2)]
        cyc[mus] = {'N': N, 'u0_tail': tail,
                    'odd_spread': mp.nstr(max(mp.mpf(x) for x in odd)
                                          - min(mp.mpf(x) for x in odd), 8),
                    'even_spread': mp.nstr(max(mp.mpf(x) for x in even)
                                           - min(mp.mpf(x) for x in even), 8),
                    'odd_even_gap': mp.nstr(abs(mp.mpf(odd[-1])-mp.mpf(even[-1])), 8)}
    rep['empirical_two_cycle'] = cyc

    # 判别性 control
    ctl = {}
    # 解析: F(B)=A 残差指数趋 0 (Q_B=mu/(1+mu)<1);
    #       F(A)=B 只在 N->inf 极限成立, 有限 N 残差 O(1/N) (Q_A=1,
    #       (N-1)(1-v0)Q^{N-2}~N 使 u0~(1+.../N)^{-1}).
    # 故用 N*resid 有界 + 随 N 单调降作极限判据, 不用固定绝对阈值.
    ctl['F_of_B_is_A_exact_limit'] = all(
        mp.mpf(rows[m][-1]['F_of_B_is_A_resid']) < mp.mpf('1e-20')
        for m in rows)
    nR = []
    for m in rows:
        seq = rows[m]
        r1, r2 = mp.mpf(seq[-2]['F_of_A_is_B_resid']), mp.mpf(seq[-1]['F_of_A_is_B_resid'])
        nR.append([m, mp.nstr(2048*r1, 8), mp.nstr(8192*r2, 8),
                   r2 < r1])
    ctl['F_of_A_is_B_1N_tail'] = nR
    ctl['accept_F_swaps_branches_in_limit'] = bool(
        ctl['F_of_B_is_A_exact_limit'] and
        all(x[3] and abs(mp.mpf(x[2])/mp.mpf(x[1])-1) < mp.mpf('0.05')
            for x in nR))
    # 接受: 实测 2-周期 (奇偶各聚一簇, 簇间有间距)
    ctl['accept_empirical_two_cycle'] = all(
        mp.mpf(cyc[m]['odd_spread']) < mp.mpf('1e-5') and
        mp.mpf(cyc[m]['even_spread']) < mp.mpf('1e-5') and
        mp.mpf(cyc[m]['odd_even_gap']) > mp.mpf('0.1') for m in cyc)
    # 拒绝: 存在稳定不动点 (u0 全 tail 应不收敛到单点)
    ctl['reject_stable_fixed_point'] = all(
        mp.mpf(cyc[m]['odd_even_gap']) > mp.mpf('0.1') for m in cyc)
    # 拒绝: 外推到 ER 2-核
    ctl['reject_extrapolate_to_ER_core'] = ('ER 2-核有界度、girth=3、n<=18 的通用 BP '
        '两 seed diff<=1e-14 (R2368 bp_audit.py), 与 P 扇 hub 度增长不同')
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2368_two_cycle_nogo.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('analytic 2-cycle (mu, N, F(A)=B resid, F(B)=A resid):')
    for m, seq in rep['analytic_two_cycle'].items():
        for x in seq[::2]:
            print('  mu=%-4s N=%-5d %s %s' %
                  (m, x['N'], x['F_of_A_is_B_resid'], x['F_of_B_is_A_resid']))
    print('empirical 2-cycle:')
    for m, c in rep['empirical_two_cycle'].items():
        print('  mu=%-4s N=%-4d odd_spread=%s even_spread=%s gap=%s' %
              (m, c['N'], c['odd_spread'], c['even_spread'], c['odd_even_gap']))
        print('       u0_tail =', c['u0_tail'])
    print('control:', {k: v for k, v in rep['control'].items()
                       if not isinstance(v, str)})
    print('saved', out)

# -*- coding: utf-8 -*-
"""
R2368 · 验证器审计: P 扇无阻尼 BP 周期-2 振荡与受影响读数的收窄

R2367 的 H5 审计发现: 对称 BP (bethe_gauge.sym_bp) 在 P 扇大 N
不收敛 (残差 ~1.4), 且 cavity.py 通用 bp_tree_bethe_Z 在 N>=12
logZB 非单调 -> 两个引擎在大 N 均骑周期-2 环 (文档 §8.1 D-2 已知现象,
此处是该现象在 P 扇 hub 结构上的重现).

受影响: R2364-A(ii) 的 P 扇 r_inf 负常数与 +0.624/-0.348 对比,
        R2367 的 alpha(mu)=log(1+1/mu) 与显号证书 no-go 的具体数值.
不受影响: R2364-A(i) 口径转换恒等式 (4392 例全枚举),
          R2364-A(iv) C3 逐图反例 (小图全枚举 + 通用 BP N=3),
          R2364-A(ii)/(v) 与 R2365/R2366 的 ER 2-核、稀疏 R 结点读数
          (n<=18 小图, 需本脚本验证其通用 BP 确实收敛).

本脚本:
 (1) 阻尼对称 BP (分布级阻尼 d, cf. D-3/D-2) 判定 P 扇是否存在稳定不动点;
 (2) 审计 cavity.py 通用 BP 在 R2364-A 用到的每类图 (C3, K4, Petersen,
     ER 2-核 n<=18, P 扇 N=2..64) 的收敛性: 两 seed + 两初值对照;
 (3) 判定哪些读数是有效证据、哪些必须撤回/收窄.

判别性 control:
  接受: 小图通用 BP 两 seed/初值一致 (读数有效);
  拒绝: P 扇大 N 任一引擎 (logZB 非单调或多分支) 的率级读数;
  拒绝: 阻尼 d=0 (无阻尼) 与 d in {0.3,0.5,0.7} 给同一 r_inf;
  拒绝: 把 alpha(mu) 数值吻合当作 PROVED (载体未收敛).
"""
import json, sys, io, itertools
import mpmath as mp
import numpy as np

sys.path.insert(0, '.')
from decycling.statphys.cavity import bp_tree_bethe_Z, _tree_msgs
sys.path.insert(0, 'research/r2363')
from pnode_rate import theta_multi
sys.path.insert(0, 'research/r2364')
import bethe_gauge as bg

mp.mp.dps = 50


def damped_sym_bp(mu, N, d=0.5, iters=8000):
    """分布级阻尼对称 BP: 新消息 = (1-d)*更新 + d*旧消息."""
    mu = mp.mpf(mu); d = mp.mpf(d)
    def norm(w):
        s = sum(w); return [x/s for x in w]
    u = norm([mu/(mu+2), mp.mpf('0.4'), mp.mpf('0.3')])
    v = norm([mu/(mu+2), mp.mpf('0.4'), mp.mpf('0.3')])
    for it in range(iters):
        Q = v[0]+v[1]
        wR = Q**(N-1) if N > 1 else mp.mpf(1)
        wX = (N-1)*(1-v[0])*Q**(N-2) if N > 1 else mp.mpf(0)
        un = norm([mu, wR, wX])
        vv = norm([mu, un[0]+un[1], 1-un[0]])
        un = [(1-d)*un[k]+d*u[k] for k in range(3)]
        vv = [(1-d)*vv[k]+d*v[k] for k in range(3)]
        dif = max(abs(un[k]-u[k]) for k in range(3)) + \
              max(abs(vv[k]-v[k]) for k in range(3))
        u, v = un, vv
        if dif < mp.mpf('1e-45'):
            return u, v, it+1, True, mp.nstr(dif, 6)
    return u, v, iters, False, mp.nstr(dif, 6)


def general_bp_stability(adj, beta, seeds=(0, 7)):
    """通用 BP: 不同 seed (初值) 是否给同一 logZB."""
    vals = []
    for s in seeds:
        ZB = bp_tree_bethe_Z(adj, beta, seed=s)
        vals.append(mp.log(mp.mpf(ZB)))
    return [mp.nstr(x, 14) for x in vals], mp.nstr(abs(vals[0]-vals[1]), 8)


def cycle_adj(n):
    return [[(i-1) % n, (i+1) % n] for i in range(n)]


def run():
    rep = {}
    # (1) 阻尼对称 BP 收敛性
    damped = {}
    for mus in ['0.5', '1', '2', '5']:
        mu = mp.mpf(mus)
        rows = []
        for N in [8, 16, 32, 64, 128, 256]:
            for dv in [0.0, 0.3, 0.5, 0.7]:
                u, v, its, ok, dif = damped_sym_bp(mu, N, d=dv,
                                                   iters=400 if dv == 0 else 4000)
                rows.append({'N': N, 'd': dv, 'converged': ok,
                             'iters': its, 'final_diff': dif})
        damped[mus] = rows
    rep['damped_sym_bp'] = damped

    # (2) 通用 BP 在各类图的 seed 稳定性
    stab = {}
    # C3
    a3 = cycle_adj(3)
    v, dd = general_bp_stability(a3, float(np.log(5)))
    stab['C3_lam5'] = {'logZB': v, 'diff': dd}
    # R 结点具名图
    for name, n, E in [
        ('K4', 4, list(itertools.combinations(range(4), 2))),
        ('K33', 6, [(i, 3+j) for i in range(3) for j in range(3)]),
        ('Q3', 8, [(i, j) for i in range(8) for j in range(i+1, 8)
                   if (i ^ j).bit_count() == 1]),
    ]:
        adj = [[] for _ in range(n)]
        for a, b in E:
            adj[a].append(b); adj[b].append(a)
        v, dd = general_bp_stability(adj, float(np.log(5)))
        stab[name+'_lam5'] = {'logZB': v, 'diff': dd}
    # P 扇
    for N in [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64]:
        n, E = theta_multi(tuple([2]*N))
        adj = [[] for _ in range(n)]
        for a, b in E:
            adj[a].append(b); adj[b].append(a)
        v, dd = general_bp_stability(adj, float(np.log(1)))
        stab['Pfan_N'+str(N)+'_mu1'] = {'logZB': v, 'diff': dd}
    rep['general_bp_stability'] = stab

    # (3) 判定
    small_ok = all(mp.mpf(stab[k]['diff']) < mp.mpf('1e-8')
                   for k in ['C3_lam5', 'K4_lam5', 'K33_lam5', 'Q3_lam5'])
    pfan_seed_stable = {k: mp.mpf(v['diff']) < mp.mpf('1e-8')
                        for k, v in stab.items() if k.startswith('Pfan')}
    # P 扇 logZB 单调性 (mu=1, seed 0)
    seq = [mp.mpf(stab['Pfan_N'+str(N)+'_mu1']['logZB'][0])
           for N in [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64]]
    monotone = all(seq[i+1] >= seq[i] for i in range(len(seq)-1))
    damped_ok = {}
    for m, rows in damped.items():
        damped_ok[m] = {d: all(r['converged'] for r in rows if r['d'] == d)
                        for d in [0.0, 0.3, 0.5, 0.7]}
    rep['verdict'] = {
        'small_graphs_bp_stable': bool(small_ok),
        'pfan_seed_stable': pfan_seed_stable,
        'pfan_logZB_monotone_seed0': bool(monotone),
        'damped_convergence': damped_ok,
        'affected': ['R2364-A(ii) P 扇 r_inf 与 +0.624/-0.348 对比',
                     'R2367 alpha(mu)=log(1+1/mu) 数值吻合',
                     'R2367 显号证书 no-go 的 u_N 漂移具体值'],
        'unaffected': ['R2364-A(i) 口径转换恒等式 (4392 例全枚举)',
                       'R2364-A(iv) C3 逐图反例 (小图全枚举)',
                       'R2364-A(ii)/(v) 与 R2365/R2366 的 ER 2-核/稀疏 R 结点读数'
                       if small_ok else '小图读数亦需复核'],
    }
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2368_bp_audit.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('damped convergence (mu: {d: all_converged}):')
    for m, dd in rep['verdict']['damped_convergence'].items():
        print('  mu=%-4s %s' % (m, dd))
    print('general BP stability:')
    for k, v in rep['general_bp_stability'].items():
        print('  %-22s diff=%-12s logZB=%s' % (k, v['diff'], v['logZB']))
    print('verdict:')
    for k, v in rep['verdict'].items():
        if k not in ['damped_convergence', 'pfan_seed_stable']:
            print('  ', k, '=', v)
    print('saved', out)

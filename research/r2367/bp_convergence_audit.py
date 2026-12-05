# -*- coding: utf-8 -*-
"""
R2367 关键审计 · 对称 BP 在大 N 是否收敛 (H5 验证器正确性)

风险: R2364-A 的 P 扇率级读数、R2367 的 alpha(mu)=log(1+1/mu)
都依赖 bethe_gauge.sym_bp 返回的不动点. 但解析上 Q_v 在
 mu/(1+mu) 与 1 之间可能周期-2 振荡; R2364-A 的通用 BP 对撞只到 N=6.
若大 N 不收敛, 全部率级读数作废, 必须改用 cavity.py 的通用 BP (无对称假设).

判定:
 (1) sym_bp 的逐步残差 (是否 < tol 提前 break);
 (2) sym_bp 的奇偶步 u0 (周期-2 检测);
 (3) sym_bp 的 logZB 与 cavity.py 通用 bp_tree_bethe_Z 在 N=8..64 对撞;
 (4) 若不一致, 用通用 BP 重算 alpha(mu) 与 r_N 并报告修正.
"""
import json, sys, io
import mpmath as mp
import numpy as np

sys.path.insert(0, '.')
from decycling.statphys.cavity import bp_tree_bethe_Z
sys.path.insert(0, 'research/r2364')
import bethe_gauge as bg
from bethe_gauge import bethe_logZ
sys.path.insert(0, 'research/r2363')
from pnode_rate import theta_multi

mp.mp.dps = 50


def sym_bp_trace(mu, N, iters=400):
    """复刻 sym_bp 但记录残差与奇偶步 u0."""
    mu = mp.mpf(mu)
    def norm(w):
        s = sum(w); return [x/s for x in w]
    u = norm([mu/(mu+2), mp.mpf('0.4'), mp.mpf('0.3')])
    v = norm([mu/(mu+2), mp.mpf('0.4'), mp.mpf('0.3')])
    trace = []
    for it in range(iters):
        Q = v[0]+v[1]
        wR = Q**(N-1) if N > 1 else mp.mpf(1)
        wX = (N-1)*(1-v[0])*Q**(N-2) if N > 1 else mp.mpf(0)
        un = norm([mu, wR, wX])
        vv = norm([mu, un[0]+un[1], 1-un[0]])
        d = max(abs(un[k]-u[k]) for k in range(3)) + \
            max(abs(vv[k]-v[k]) for k in range(3))
        u, v = un, vv
        if it >= iters-6:
            trace.append([it, mp.nstr(u[0], 8), mp.nstr(v[0]+v[1], 8),
                          mp.nstr(d, 6)])
        if d < mp.mpf('1e-50'):
            return u, v, it+1, True, trace
    return u, v, iters, False, trace


def run():
    rep = {}
    conv, collide = {}, {}
    for mus in ['0.5', '1', '2', '5']:
        mu = mp.mpf(mus)
        conv[mus] = {}
        for N in [8, 16, 32, 64]:
            u, v, its, ok, tr = sym_bp_trace(mu, N)
            conv[mus][str(N)] = {'converged': ok, 'iters': its,
                                 'last6': tr[-4:]}
    rep['sym_bp_convergence'] = conv

    # 与通用 BP 对撞
    for mus in ['0.5', '1', '2']:
        mu = mp.mpf(mus)
        beta = float(np.log(float(mu)))
        rows = []
        for N in [8, 12, 16, 24, 32, 48, 64]:
            n, E = theta_multi(tuple([2]*N))
            adj = [[] for _ in range(n)]
            for a, b in E:
                adj[a].append(b); adj[b].append(a)
            ZB_gen = bp_tree_bethe_Z(adj, beta, seed=0)
            u, v, _ = bg.sym_bp(mu, N)
            logZB_sym, _ = bethe_logZ(mu, N, u, v)
            rows.append([N, mp.nstr(mp.log(mp.mpf(ZB_gen)), 12),
                         mp.nstr(logZB_sym, 12),
                         mp.nstr(abs(mp.log(mp.mpf(ZB_gen))-logZB_sym), 8)])
        collide[mus] = rows
    rep['collision'] = collide
    rep['verdict'] = {
        'all_sym_converged': bool(all(
            conv[m][n]['converged'] for m in conv for n in conv[m])),
        'max_collision_diff': mp.nstr(max(
            mp.mpf(r[3]) for rows in collide.values() for r in rows), 8),
        'collision_ok': bool(all(
            mp.mpf(r[3]) < mp.mpf('1e-8') for rows in collide.values()
            for r in rows)),
    }
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2367_bp_convergence_audit.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('sym_bp convergence (mu,N -> converged, iters, last u0/Qv/d):')
    for m, d in rep['sym_bp_convergence'].items():
        for n, v in d.items():
            if n in ['8', '64']:
                print('  mu=%-4s N=%-3s conv=%-5s iters=%-4s tail=%s' %
                      (m, n, v['converged'], v['iters'], v['last6'][-1]))
    print('collision (mu, N, logZB_gen, logZB_sym, |diff|):')
    for m, rows in rep['collision'].items():
        for r in rows:
            if r[0] in [8, 32, 64]:
                print('  mu=%-4s N=%-3d %s %s %s' % (m, r[0], r[1], r[2], r[3]))
    print('verdict:', rep['verdict'])
    print('saved', out)

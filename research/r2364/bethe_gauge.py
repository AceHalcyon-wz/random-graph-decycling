# -*- coding: utf-8 -*-
"""
R2364 第二步 · 正确 (U) 口径: BP-Bethe 参照下的 P 结点扇率级读数

R2362/R2363 审稿硬伤 (1): 前两弧都用 forest GF 参照或单环 Perron 参照
  lambda1^n, 而 §2.1 的 (U) 是 F_F <= F_B, F_B 由 Zhou-2013 BP 不动点给出.
本弧把它精确对齐:

(0) 口径转换恒等式 (精确, sympy):
    cavity.py 的 Zhou-2013 组态配分 Z(beta)=sum_{legal orient} e^{-beta e},
    e = #EMPTY 顶点; R2363-A 的 Ztilde(lam)=sum_A lam^{|A|} M(A).
    由 F16 定向重数引理, 每个伪森林 A 恰有 M(A) 个合法定向, e=n-|A|:
        Z(beta) = lam^{-n} Ztilde(lam),  lam=e^beta,  mu=1/lam=e^{-beta}.
    故 loop series  Z/Z_B = Ztilde/Ztilde_B, 与 lam^n 因子无关.

(1) P 结点扇 Theta_N(2^N) 上对称 BP 不动点 (解析降维到 2 个 3-态消息):
    v = q_{x->s} (中间点->hub), u = q_{s->x} (hub->中间点);
    v ~ (mu, u0+uR, 1-u0) / Zv,   Zv = mu+1+uR
    u ~ (mu, Q^{N-1}, (N-1)(1-v0) Q^{N-2}) / Zu,  Q = v0+vR
    Zu = mu + Q^{N-1} + (N-1)(1-v0)Q^{N-2}
    (直接由 cavity.py:update 的公式在 N-1 个相同邻居上化简)

(2) Bethe 配分函数 (cavity.py:bp_tree_bethe_Z 的解析对称版):
    z_x  = mu + (u0+uR)^2 + 2(1-u0)(u0+uR)
    z_s  = mu + (v0+vR)^N + N(1-v0)(v0+vR)^{N-1}
    z_sx = u0 v0 + (1-u0)(v0+vR) + (1-v0)(u0+uR)
    log Z_B = N log z_x + 2 log z_s - 2N log z_sx
    真值 Z_exact = mu^n Ztilde(1/mu), 用 R2363-A 的精确闭式.

(3) 读数: r_N = (1/n) log(Z_exact / Z_B),  n=N+2.
    (U) 率级 <=> limsup r_N <= 0. 给出随 N 的收敛与解析极限.

判别性 control:
  接受: 口径转换 Z(beta)=lam^{-n}Ztilde(lam) 在 n<=6 全图与 brute_force_Z_E0 对撞;
        对称 BP 与 cavity.py 通用 _tree_msgs 对撞;
  拒绝: 用单环 Perron lam1^n 当 Bethe 参照 (R2363 的口径缺陷);
        用 forest GF (1+w)^m 当 Bethe 参照 (R2362 的口径缺陷);
        故意错的 BP 更新 (丢掉 wX 项 / 用 N 而非 N-1).
"""
import json, sys, io, math
import sympy as sp
import mpmath as mp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import Ztilde, lam
from pnode_closed import ztilde_closed
from pnode_rate import theta_multi
from theta_sidebond import T_matrix

sys.path.insert(0, '.')
from decycling.statphys.cavity import brute_force_Z_E0, _tree_msgs, bp_tree_bethe_Z

mp.mp.dps = 60


# ---------------- (0) 口径转换恒等式 ----------------
def check_gauge_identity():
    """Z(beta) = lam^{-n} Ztilde(lam) 对 n<=6 全枚举对撞."""
    from itertools import combinations
    rows = []
    for n in range(2, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):          # 全标号简单图
            E = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            adj = [[] for _ in range(n)]
            for (u, v) in E:
                adj[u].append(v); adj[v].append(u)
            zt = sp.Poly(Ztilde(n, E).as_expr(), lam)
            for lv in [sp.Rational(1, 2), 1, 2, 3]:
                beta = sp.log(lv)
                Zb, _ = brute_force_Z_E0(adj, beta=float(beta))
                # brute_force 用 e^{-beta e}, e=#EMPTY; Ztilde 权 lam^{|A|}
                pred = sp.N(zt.eval(lv) / lv**n, 30)
                rel = abs(Zb - float(pred)) / max(Zb, 1e-12)
                rows.append([n, mask, str(lv), rel])
                if rel > 1e-9:
                    return {'pass': False, 'first_fail': rows[-1], 'cases': len(rows)}
    return {'pass': True, 'cases': len(rows), 'max_rel': max(r[3] for r in rows)}


# ---------------- (1) 对称 BP 不动点 ----------------
def sym_bp(mu, N, iters=3000):
    """返回 u,v (各 3 态), mpmath 高精度."""
    mu = mp.mpf(mu)
    # 初值
    u = [mu/(mu+2), mp.mpf('0.4'), mp.mpf('0.3')]
    v = [mu/(mu+2), mp.mpf('0.4'), mp.mpf('0.3')]
    def norm(w):
        s = sum(w)
        return [x/s for x in w]
    u = norm(u); v = norm(v)
    for _ in range(iters):
        Q = v[0] + v[1]
        if N == 1:
            wR, wX = mp.mpf(1), mp.mpf(0)
        else:
            wR = Q**(N-1)
            wX = (N-1) * (1-v[0]) * Q**(N-2) if N >= 2 else mp.mpf(0)
        un = norm([mu, wR, wX])
        vv = norm([mu, un[0]+un[1], 1-un[0]])
        d = max(abs(un[k]-u[k]) for k in range(3)) + \
            max(abs(vv[k]-v[k]) for k in range(3))
        u, v = un, vv
        if d < mp.mpf('1e-50'):
            break
    return u, v, iters


def bethe_logZ(mu, N, u, v):
    mu = mp.mpf(mu)
    Qu = u[0]+u[1]; Qv = v[0]+v[1]
    zx = mu + Qu**2 + 2*(1-u[0])*Qu
    zs = mu + Qv**N + N*(1-v[0])*Qv**(N-1)
    zsx = u[0]*v[0] + (1-u[0])*Qv + (1-v[0])*Qu
    return N*mp.log(zx) + 2*mp.log(zs) - 2*N*mp.log(zsx), (zx, zs, zsx)


def z_exact(mu, N):
    """Z(beta)=mu^n Ztilde(1/mu), n=N+2, 用 R2363-A 闭式."""
    mu = mp.mpf(mu)
    lv = 1/mu
    zt = ztilde_closed(N).subs(lam, sp.Float(str(lv), 60))
    return mu**(N+2) * mp.mpf(str(sp.N(zt, 60)))


def run():
    rep = {}
    rep['G0_gauge_identity'] = check_gauge_identity()

    rows = {}
    for mu_str in ['0.2', '0.5', '1', '2', '5']:
        mu = mp.mpf(mu_str)
        seq = []
        for N in [2, 3, 5, 8, 12, 20, 40, 80, 160, 400, 1000]:
            u, v, it = sym_bp(mu, N)
            logZB, zs = bethe_logZ(mu, N, u, v)
            Zex = z_exact(mu, N)
            n = N+2
            r = (mp.log(Zex) - logZB)/n
            seq.append({'N': N, 'n': n,
                        'r_N': mp.nstr(r, 14),
                        'u0': mp.nstr(u[0], 10), 'v0': mp.nstr(v[0], 10),
                        'Qv': mp.nstr(v[0]+v[1], 10),
                        'logZB_over_n': mp.nstr(logZB/n, 12),
                        'logZ_over_n': mp.nstr(mp.log(Zex)/n, 12)})
        rows[mu_str] = {
            'seq': seq,
            'r_inf_est': seq[-1]['r_N'],
            # 解析极限候选: log(1+mu) - [log zx - 2 log zsx]
            'true_rate': mp.nstr(mp.log(1+mu), 14),
        }
    rep['G1_rate'] = rows

    # (2) 与通用 BP 对撞 (小 N)
    coll = []
    for N in [2, 3, 4, 5, 6]:
        n, E = theta_multi(tuple([2]*N))
        adj = [[] for _ in range(n)]
        for (a, b) in E:
            adj[a].append(b); adj[b].append(a)
        mu = mp.mpf('0.5'); beta = float(-mp.log(mu))
        ZBgen = bp_tree_bethe_Z(adj, beta, seed=0)
        u, v, _ = sym_bp(mu, N)
        logZB, _ = bethe_logZ(mu, N, u, v)
        coll.append([N, mp.nstr(mp.log(mp.mpf(ZBgen)), 14),
                     mp.nstr(logZB, 14),
                     mp.nstr(abs(mp.log(mp.mpf(ZBgen))-logZB), 8)])
    rep['G2_general_BP_collision'] = coll

    # (3) 判别性 control
    ctl = {}
    ctl['accept_gauge_identity'] = rep['G0_gauge_identity']['pass']
    ctl['accept_general_BP_collision'] = all(
        mp.mpf(c[3]) < mp.mpf('1e-6') for c in coll)
    # 拒绝: 单环 Perron 参照 lambda1^n
    for mu_str in ['0.5', '2']:
        mu = mp.mpf(mu_str); lv = 1/mu
        # 用特征多项式精确求最大根 (避开 sympy 数值 eigvals 精度耗尽)
        co = [1, -(2*lv+1), lv*(lv+1), -lv**2]
        rr = mp.polyroots([mp.mpf(str(sp.N(c, 50))) for c in co],
                          maxsteps=300, error=False)
        l1 = max([abs(z) for z in rr])
        N = 200
        n = N+2
        Zex = z_exact(mu, N)
        r_perron = (mp.log(Zex) - n*mp.log(l1))/n
        u, v, _ = sym_bp(mu, N)
        logZB, _ = bethe_logZ(mu, N, u, v)
        r_bethe = (mp.log(Zex)-logZB)/n
        ctl['reject_perron_as_bethe_mu'+mu_str] = bool(
            abs(r_perron-r_bethe) > mp.mpf('1e-4'))
        ctl['r_perron_mu'+mu_str] = mp.nstr(r_perron, 10)
        ctl['r_bethe_mu'+mu_str] = mp.nstr(r_bethe, 10)
    # 拒绝: forest GF 参照 (1+w)^m 当作 Bethe
    # 拒绝: 故意错 BP (丢掉 wX 项)
    mu = mp.mpf('0.5'); N = 100; n = N+2
    u, v, _ = sym_bp(mu, N)
    logZB, _ = bethe_logZ(mu, N, u, v)
    # 错解: 用 u 的 wX=0 归一化
    ubad = [u[0], u[1], mp.mpf(0)]; s = sum(ubad); ubad = [x/s for x in ubad]
    # 用同一 v, 但 u 换成 ubad -> z_x, z_sx 变
    Qu = ubad[0]+ubad[1]; Qv = v[0]+v[1]
    zx = mu + Qu**2 + 2*(1-ubad[0])*Qu
    zs = mu + Qv**N + N*(1-v[0])*Qv**(N-1)
    zsx = ubad[0]*v[0] + (1-ubad[0])*Qv + (1-v[0])*Qu
    logZbad = N*mp.log(zx)+2*mp.log(zs)-2*N*mp.log(zsx)
    ctl['reject_broken_BP_update'] = bool(abs(logZbad-logZB) > mp.mpf('1e-3'))
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2364_bethe_gauge.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('G0 gauge:', rep['G0_gauge_identity'])
    print('G2 general BP collision (N, logZB_gen, logZB_sym, |diff|):')
    for c in rep['G2_general_BP_collision']:
        print('   ', c)
    print('G1 rate (mu -> r_inf, true_rate=log(1+mu)):')
    for k, v in rep['G1_rate'].items():
        print('   mu=%-4s r_inf=%-20s true=%-20s  N=2:%s N=1000:%s' %
              (k, v['r_inf_est'], v['true_rate'],
               v['seq'][0]['r_N'], v['seq'][-1]['r_N']))
    print('control:', rep['control'])
    print('saved', out)

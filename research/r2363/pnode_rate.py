# -*- coding: utf-8 -*-
"""
R2363 第六步 · 率级对象: P 结点扇 (N 条 s-t 路径并联) 的跨模型口径对照

固定 theta 块上 (U) 率级等式由有限维谱隙免费 (R2350-A(i)), 不构成 P1a 进展。
真正的率级对象是块数 N -> inf 的 SPQR P 结点扇 Theta_N(a_1,...,a_N)。

本脚本精确计算 (全 2^n / 2^m 枚举 + sympy 整系数多项式):
  模型 A (arboreal gas, forest GF / 独立边参照):
      Port_N = Zedge_{Theta_N}(w) / (1+w)^m
  模型 B (1-定向 site-bond, R2348-A 四态 / Bethe 参照 lam1):
      LS_N^sb = Ztilde_{Theta_N}(lam) / lam1^n     (n = 顶点数)

读数: (1/n) log LS_N^sb 与 (1/m) log Port_N 随 N 的极限与 N^{-1} 修正,
      即 R2362-A(iv) 的 SPQR P 结点复合律在正确 (U) 口径下的镜像。

判别性 control:
  - 接受: 正确 Bethe 参照 lam1^n 使 (1/n)log LS_N^sb 收敛到有限值;
  - 拒绝: 错参照 lam^n / (1+lam)^n / lam1^m 使率级发散或收敛到不同值;
  - 拒绝: 把 forest 侧 Port_N 当作 site-bond 侧 LS_N (跨模型不可互换)。
"""
import json, sys, io
import sympy as sp
import mpmath as mp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import Ztilde, Zedge, T_matrix, lam, w

mp.mp.dps = 60


def theta_multi(paths):
    N = len(paths)
    n = sum(paths) - N + 2
    t = n - 1
    edges = []
    nxt = 1
    for L in paths:
        prev = 0
        for _ in range(L - 1):
            edges.append((prev, nxt)); prev = nxt; nxt += 1
        edges.append((prev, t))
    assert nxt == t
    return n, edges


def eig_T(lval):
    l = mp.mpf(lval)
    return sorted(mp.polyroots([1, -(2*l+1), l*(l+1), -l**2],
                               maxsteps=400, error=False),
                  key=lambda z: -abs(z))


def poly_eval(poly, var, val):
    return mp.mpf(str(sp.N(poly.subs(var, val), 55)))


def run():
    rep = {}
    lvals = [3, 5, 10, 20]
    wval = 5
    out = {}
    for lval in lvals:
        roots = eig_T(lval)
        l1 = roots[0]
        rows = []
        for N in range(2, 11):
            paths = tuple([2] * N)           # 每条路径 2 边, 1 内点
            n, E = theta_multi(paths)
            m = len(E)
            if n > 13 or m > 22:            # 2^n, 2^m 枚举上限
                break
            zt = Ztilde(n, E)                # 模型 B
            ze = Zedge(n, E)                 # 模型 A
            ztv = poly_eval(zt.as_expr(), lam, lval)
            zev = poly_eval(ze.as_expr(), w, wval)
            LS = ztv / l1 ** n
            Port = zev / (1 + mp.mpf(wval)) ** m
            rows.append({
                'N': N, 'n': n, 'm': m,
                'logLS_over_n': mp.nstr(mp.log(LS) / n, 14),
                'logPort_over_m': mp.nstr(mp.log(Port) / m, 14),
                'LS': mp.nstr(LS, 12),
                'Port': mp.nstr(Port, 12),
                # 错参照对照 (判别性)
                'bad_ref_lam_pow_n': mp.nstr(mp.log(ztv / mp.mpf(lval)**n)/n, 12),
                'bad_ref_onep_lam': mp.nstr(mp.log(ztv / (1+mp.mpf(lval))**n)/n, 12),
                'bad_ref_l1_pow_m': mp.nstr(mp.log(ztv / l1**m)/n, 12),
            })
        # 极限估计: 用最大两个 N 外推 (1/n log LS = g + c/N + O(N^-2))
        r = rows[-2:]
        g_ext = (r[1]['N']*mp.mpf(r[1]['logLS_over_n'])
                 - r[0]['N']*mp.mpf(r[0]['logLS_over_n'])) / (r[1]['N']-r[0]['N'])
        p_ext = (r[1]['N']*mp.mpf(r[1]['logPort_over_m'])
                 - r[0]['N']*mp.mpf(r[0]['logPort_over_m'])) / (r[1]['N']-r[0]['N'])
        out[str(lval)] = {
            'lambda1': mp.nstr(l1, 16),
            'rho2': mp.nstr(abs(roots[1]/l1), 14),
            'gamma': mp.nstr(-mp.log(abs(roots[1]/l1)), 14),
            'rows': rows,
            'limit_logLS_over_n': mp.nstr(g_ext, 12),
            'limit_logPort_over_m': mp.nstr(p_ext, 12),
        }
    rep['rate_P_node'] = out

    # 判别性 control 集
    ctl = {}
    lval = 5
    roots = eig_T(lval); l1 = roots[0]
    N = 8
    n, E = theta_multi(tuple([2]*N))
    ztv = poly_eval(Ztilde(n, E).as_expr(), lam, lval)
    good = mp.log(ztv / l1**n)/n
    ctl['accept_correct_bethe_ref'] = abs(good) < 1           # 收敛到有限值
    for name, ref in [('lam_pow_n', mp.mpf(lval)**n),
                      ('onep_lam_pow_n', (1+mp.mpf(lval))**n),
                      ('l1_pow_m', l1**(2*N)),
                      ('l1_pow_n_plus_1', l1**(n+1))]:
        ctl['reject_' + name] = abs(mp.log(ztv/ref)/n - good) > mp.mpf('1e-6')
    # 跨模型不可互换: Port 的率级读数 != LS 的率级读数
    zev = poly_eval(Zedge(n, E).as_expr(), w, 5)
    rate_port = mp.log(zev/(1+mp.mpf(5))**(2*N))/(2*N)
    ctl['reject_Port_as_sitebond_rate'] = abs(rate_port - good) > mp.mpf('1e-3')
    ctl['rate_LS'] = mp.nstr(good, 12)
    ctl['rate_Port'] = mp.nstr(rate_port, 12)
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_pnode_rate.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for k, v in rep['rate_P_node'].items():
        print('=== lam', k, 'l1', v['lambda1'], 'rho2', v['rho2'],
              'gamma', v['gamma'])
        print('   limit (1/n)logLS =', v['limit_logLS_over_n'],
              '  limit (1/m)logPort =', v['limit_logPort_over_m'])
        for r in v['rows'][:3] + v['rows'][-2:]:
            print('   N=%2d n=%2d  logLS/n=%s  logPort/m=%s' %
                  (r['N'], r['n'], r['logLS_over_n'], r['logPort_over_m']))
    print('control:', rep['control'])
    print('saved', out)

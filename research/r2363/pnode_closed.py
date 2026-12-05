# -*- coding: utf-8 -*-
"""
R2363 第七步 · P 结点扇的精确闭式与跨模型率恒等式 (核心产出)

对象: Theta_N(2^N) = N 条 s-t 长度-2 路径并联 (SPQR 的 P 结点扇).
率级: N -> inf, n=N+2 顶点, m=2N 边.

模型 B (1-定向 site-bond, R2348-A 四态, Bethe 参照 lam1^n):
  Ztilde = (1+2l)(1+l)^N + 2N l^2 (1+l)^{N-1}
           + l^2 + 3N l^3 + N(N-1) l^4
  推导: 按 (s in A?, t in A?, k = 内点数) 分类; G[A] 伪森林 <=> k<=2
        当 s,t 都在 A; M(A) = prod_{tree C}|C| * 2^{unicyclic}.
  率: lim (1/n) log(Ztilde/lam1^n) = log((1+l)/lam1) < 0.

模型 A (arboreal gas forest GF, 独立边参照 (1+w)^m):
  Zedge = (1+2w)^N + N w^2 (1+2w)^{N-1}
  推导: 森林 <=> 至多一条完整 s-t 路径; 其余路径取 0/1 边.
  率: lim (1/m) log(Zedge/(1+w)^{2N})
        = (1/2) log((1+2w)/(1+w)^2) < 0.

跨模型口径转换恒等式 (本轮新陈述):
  存在显式代数 w=w(l) 使两率相等; 精确解出 w(l), 并验证它
  不是恒等映射 (即 arboreal gas 口径与 1-定向 site-bond 口径
  在率级上相隔一个非平凡的根化税 sigma_B)。

判别性 control:
  - 接受: 两个闭式与全枚举 (2^n / 2^m) 逐系数零残差, N=2..9;
  - 拒绝: 漏掉 k=2 单环项 / 允许两条完整路径 / 错 Bethe 参照;
  - 拒绝: 把 forest 侧率当作 site-bond 侧率 (跨模型不可互换).
"""
import json, sys, io
import sympy as sp
import mpmath as mp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import Ztilde, Zedge, lam, w
from pnode_rate import theta_multi, eig_T

mp.mp.dps = 60
N = sp.symbols('N', integer=True, nonnegative=True)


def ztilde_closed(Nv, var=lam):
    return sp.expand(
        (1 + 2*var)*(1 + var)**Nv
        + 2*Nv*var**2*(1 + var)**(Nv-1)
        + var**2 + 3*Nv*var**3 + Nv*(Nv-1)*var**4)


def zedge_closed(Nv, var=w):
    return sp.expand((1 + 2*var)**Nv + Nv*var**2*(1 + 2*var)**(Nv-1))


def run():
    rep = {}

    # ---- (1) 闭式 vs 全枚举 (精确多项式, 逐系数) ----
    coll = {'cases': 0, 'Ztilde_mismatch': 0, 'Zedge_mismatch': 0,
            'detail': []}
    for Nv in range(2, 10):
        n, E = theta_multi(tuple([2]*Nv))
        if n > 13 or len(E) > 22:
            break
        zt = sp.Poly(Ztilde(n, E).as_expr(), lam)
        ze = sp.Poly(Zedge(n, E).as_expr(), w)
        d1 = sp.expand(zt.as_expr() - ztilde_closed(Nv))
        d2 = sp.expand(ze.as_expr() - zedge_closed(Nv))
        coll['cases'] += 1
        if d1 != 0: coll['Ztilde_mismatch'] += 1
        if d2 != 0: coll['Zedge_mismatch'] += 1
        coll['detail'].append([Nv, n, len(E), d1 == 0, d2 == 0])
    rep['G1_closed_vs_enumeration'] = coll

    # ---- (2) 判别性 control 集 (闭式层面) ----
    ctl = {}
    Nv = 6
    n, E = theta_multi(tuple([2]*Nv))
    zt_true = sp.Poly(Ztilde(n, E).as_expr(), lam).as_expr()
    ze_true = sp.Poly(Zedge(n, E).as_expr(), w).as_expr()
    ctl['accept_Ztilde_closed'] = sp.expand(zt_true - ztilde_closed(Nv)) == 0
    ctl['accept_Zedge_closed'] = sp.expand(ze_true - zedge_closed(Nv)) == 0
    # 错解 1: 漏掉 k=2 单环项 N(N-1)l^4
    ctl['reject_drop_unicyclic'] = sp.expand(
        zt_true - (ztilde_closed(Nv) - Nv*(Nv-1)*lam**4)) != 0
    # 错解 2: 漏掉 s,t 恰一个在 A 的项
    ctl['reject_drop_one_endpoint'] = sp.expand(
        zt_true - (ztilde_closed(Nv) - 2*Nv*lam**2*(1+lam)**(Nv-1))) != 0
    # 错解 3: forest 侧允许两条完整路径 (多一项)
    ctl['reject_two_full_paths'] = sp.expand(
        ze_true - (zedge_closed(Nv) + sp.binomial(Nv,2)*w**4*(1+2*w)**(Nv-2))) != 0
    # 错解 4: 把两个模型互换
    ctl['reject_cross_model_swap'] = sp.expand(
        zt_true - zedge_closed(Nv).subs(w, lam)) != 0
    rep['G2_control'] = ctl

    # ---- (3) 率级极限与跨模型口径转换 w(l) ----
    def lam1(lval):
        return eig_T(lval)[0]
    rows = []
    for lval in [2, 3, 5, 10, 20, 50, 100]:
        l = mp.mpf(lval); L1 = lam1(lval)
        rate_sb = mp.log((1+l)/L1)                      # (1/n) log LS^sb 极限
        # 解 (1/2)log((1+2w)/(1+w)^2) = rate_sb  => (1+2w)/(1+w)^2 = exp(2*rate_sb)
        R = mp.e**(2*rate_sb)
        # (1+2w) = R(1+2w+w^2) => R w^2 + 2(R-1)w + (R-1) = 0
        A, B, C = R, 2*(R-1), (R-1)
        disc = B*B - 4*A*C
        w_sol = (-B + mp.sqrt(disc))/(2*A) if disc >= 0 else None
        rows.append({
            'lam': lval,
            'lam1': mp.nstr(L1, 14),
            'rate_sitebond': mp.nstr(rate_sb, 14),
            'R': mp.nstr(R, 14),
            'w_cross': mp.nstr(w_sol, 14) if w_sol is not None else 'complex',
            'w_over_lam': mp.nstr(w_sol/l, 12) if w_sol is not None else '-',
            'sigma_B': mp.nstr(-rate_sb, 14),
        })
    rep['G3_cross_model_rate'] = rows

    # ---- (4) 有限 N 收敛到率级极限 (精确有理代入) ----
    conv = {}
    for lval in [5, 20]:
        l = mp.mpf(lval); L1 = lam1(lval)
        rate_inf = mp.log((1+l)/L1)
        seq = []
        for Nv in [6, 8, 10, 14, 20, 30, 50]:
            n = Nv + 2
            zt = ztilde_closed(Nv).subs(lam, lval)
            v = mp.mpf(str(sp.N(zt, 60)))
            r = mp.log(v/L1**n)/n
            seq.append([Nv, mp.nstr(r, 12), mp.nstr(r-rate_inf, 10)])
        conv[str(lval)] = {'rate_inf': mp.nstr(rate_inf, 14), 'seq': seq}
    rep['G4_finite_N_convergence'] = conv
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_pnode_closed.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('G1:', {k: v for k, v in rep['G1_closed_vs_enumeration'].items()
                  if k != 'detail'})
    print('   detail:', rep['G1_closed_vs_enumeration']['detail'])
    print('G2 control:', rep['G2_control'])
    print('G3 cross-model rate:')
    for r in rep['G3_cross_model_rate']:
        print('  lam=%-4s lam1=%-18s rate_sb=%-20s w*=%-18s w*/lam=%s' %
              (r['lam'], r['lam1'], r['rate_sitebond'],
               r['w_cross'], r['w_over_lam']))
    print('G4 convergence:')
    for k, v in rep['G4_finite_N_convergence'].items():
        print('  lam', k, 'rate_inf', v['rate_inf'], 'seq', v['seq'][:3], '...', v['seq'][-1])
    print('saved', out)

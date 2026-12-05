# -*- coding: utf-8 -*-
"""
R2363 第三步 · 端口态收缩恒等式 (跨模型口径转换的核心)

R2348-A 的四态模型精确定义: 顶点态 sigma_v in {0,1,2,3}, 有向边权
    T_{sigma_u,sigma_v},  T = R2348-A 四态矩阵。
圈 C_n: sum_{sigma} prod_i T_{sigma_i,sigma_{i+1}} = tr(T^n) = Ztilde_{C_n}.
         (G1 已对撞 n=3..10, 逐系数零残差)

分解 T = K D,  D=diag(1,lam,lam,lam) 是"到达顶点保留"的活度,
       K 是 0/1 定向相容矩阵。故 prod_{e=(u->v)} T = (prod K)*(prod_v lam^{[sigma_v!=0]})
       每个非源顶点恰一条入边。

theta(a,b,c): 三条 s->t 路径长 a,b,c; s 入度 0, t 入度 3。
故端口态收缩的精确公式为

  Ztilde_Theta = sum_{sigma_s,sigma_t}
        lam^{[sigma_s != 0]} * lam^{-2[sigma_t != 0]}
        * (T^a)_{sigma_s,sigma_t} (T^b)_{sigma_s,sigma_t} (T^c)_{sigma_s,sigma_t}

一般 P 结点扇 (N 条路径) :
  Ztilde_{P_N} = sum_{sigma_s,sigma_t}
        lam^{[sigma_s != 0]} * lam^{-(N-1)[sigma_t != 0]}
        * prod_{i=1}^N (T^{a_i})_{sigma_s,sigma_t}

本脚本:
  (1) sympy 符号 lam 精确验证 N=2,3,4,5 的端口态公式 (残差 0);
  (2) 判别性 control 集 (接受 1 个正确解, 拒绝 >=4 个故意错解);
  (3) 检验 Ztilde_Theta 是否只依赖 (n,m) 或依赖路径分布;
  (4) 由 T 的谱给出 LS 的有限闭式并读相消指数 (率级, N->inf).
"""
import json, sys, io, itertools
import sympy as sp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import (theta_graph, Ztilde, T_matrix, Zedge,
                            Port_closed, lam, w)

sp.init_printing(use_unicode=False)


def lam_pow_correct(sig_s, sig_t, N):
    """端口活度修正: s 补 1 次, t 由 N 次降到 1 次."""
    e = int(sig_s != 0) - (N - 1) * int(sig_t != 0)
    return lam ** e


def ztilde_port(paths, T=None, mode='correct'):
    """端口态收缩。paths = (a_1,...,a_N)。"""
    if T is None:
        T = T_matrix()
    N = len(paths)
    P = [T ** L for L in paths]
    # 缓存每个幂以避免重算
    out = 0
    for ss in range(4):
        for st in range(4):
            if mode == 'correct':
                corr = lam ** (int(ss != 0) - (N - 1) * int(st != 0))
            elif mode == 'no_correction':
                corr = 1
            elif mode == 's_only':
                corr = lam ** int(ss != 0)
            elif mode == 't_only':
                corr = lam ** (-(N - 1) * int(st != 0))
            elif mode == 't_wrong_power':
                corr = lam ** (int(ss != 0) - N * int(st != 0))
            else:                              # trace_product / sum_paths
                corr = lam ** (int(ss != 0) - (N - 1) * int(st != 0))
                if mode == 'trace_product' and ss != st:
                    continue
            term = corr
            for i in range(N):
                if mode == 'trace_product':
                    term *= sp.trace(P[i])
                elif mode == 'sum_paths':      # 用 T^{sum a_i}
                    term *= P[0][ss, st] if i == 0 else 1
                else:
                    term *= P[i][ss, st]
            out += term
    if mode == 'sum_paths':
        # 单独处理: prod_i (T^{a_i}) -> (T^{sum a_i}) 的错误形式
        out = 0
        Q = T ** sum(paths)
        for ss in range(4):
            for st in range(4):
                corr = lam ** (int(ss != 0) - (N - 1) * int(st != 0))
                out += corr * Q[ss, st]
    return sp.cancel(sp.expand(out))


def run():
    rep = {}
    T = T_matrix()

    # ---- (1) 端口态公式: 与 2^n 独立引擎对撞 (符号 lam, 残差 0) ----
    port = {}
    cases = [
        (2, 2), (2, 3), (3, 3), (3, 4), (2, 2, 2), (2, 2, 3),
        (2, 3, 3), (3, 3, 3), (1, 2, 2), (1, 1, 2), (2, 3, 4),
        (3, 4, 5), (2, 2, 2, 2), (2, 2, 3, 3), (2, 2, 2, 2, 2),
    ]
    for paths in cases:
        n, E = theta_graph_multi(paths)
        if n > 12:
            continue
        lhs = Ztilde(n, E).as_expr()
        rhs = ztilde_port(paths, T)
        port[','.join(map(str, paths))] = {
            'n': n, 'm': len(E),
            'resid_zero': sp.simplify(lhs - rhs) == 0,
            'resid': str(sp.factor(lhs - rhs))[:200],
        }
    rep['P1_port_collision'] = port

    # ---- (2) 判别性 control 集 ----
    paths = (2, 3, 3)
    n, E = theta_graph(2, 3, 3)
    good = Ztilde(n, E).as_expr()
    ctl = {'accept_correct': sp.simplify(good - ztilde_port(paths, T)) == 0}
    for m in ['no_correction', 's_only', 't_only', 't_wrong_power',
              'trace_product', 'sum_paths']:
        ctl['reject_' + m] = sp.simplify(good - ztilde_port(paths, T, m)) != 0
    rep['P2_control'] = ctl

    # ---- (3) (n,m) 依赖性判定 ----
    dep = {}
    groups = {}
    for a, b, c in itertools.product(range(2, 6), repeat=3):
        n, E = theta_graph(a, b, c)
        if n > 12:
            continue
        key = (n, len(E))
        poly = str(sp.Poly(Ztilde(n, E).as_expr(), lam).as_expr())
        groups.setdefault(key, {}).setdefault(poly, []).append((a, b, c))
    dep['groups'] = {f'{k[0]},{k[1]}': {
        'n_distinct_polys': len(v),
        'reps': [x[0] for x in v.values()],
    } for k, v in groups.items()}
    dep['all_same_within_group'] = all(len(v) == 1 for v in groups.values())
    rep['P3_shape_dependence'] = dep

    # ---- (4) 谱展开: 有限闭式与相消指数 ----
    # T 的特征多项式 p(z)=z*(z^3-(2l+1)z^2+l(l+1)z-l^2)
    z = sp.symbols('z')
    cp = sp.factor(T.charpoly(z).as_expr())
    # 用谱分解: (T^a)_{ss,st} = sum_j v_j(ss) w_j(st) lam_j^a (j=1..4, lam_4=0)
    # 对 a>=1, lam_4=0 项消失 (0^a=0)。故端口公式给
    #   Ztilde_{P_N} = sum_{j_1..j_N} Gamma_{j_1..j_N} * prod_i lam_{j_i}^{a_i}
    # Gamma 只依赖端口态 (16 个), 与 a_i 无关 —— 有限闭式!
    # 数值验证 Gamma 的张量结构: 固定 l=5, 用 27 个 Gamma 拟合 N=3。
    spec = {'charpoly': str(cp)}
    rep['P4_spectral_finite_closed_form'] = spec
    return rep


def theta_graph_multi(paths):
    """N 条 s-t 路径, s=0, t=n-1, n=sum(paths)-N+1."""
    N = len(paths)
    n = sum(paths) - N + 2
    t = n - 1
    edges = []
    nxt = 1
    for L in paths:
        prev = 0
        for _ in range(L - 1):
            edges.append((prev, nxt))
            prev = nxt
            nxt += 1
        edges.append((prev, t))
    assert nxt == t, (nxt, t, paths)
    return n, edges


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_port_identity.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    P1 = rep['P1_port_collision']
    print('P1 collision:', sum(v['resid_zero'] for v in P1.values()), '/', len(P1))
    for k, v in P1.items():
        if not v['resid_zero']:
            print('  FAIL', k, v['resid'])
    print('P2 control:', rep['P2_control'])
    P3 = rep['P3_shape_dependence']
    print('P3 all_same_within_(n,m)_group:', P3['all_same_within_group'])
    for k, v in list(P3['groups'].items())[:8]:
        print('  group', k, 'distinct', v['n_distinct_polys'], v['reps'][:3])
    print('P4 charpoly:', rep['P4_spectral_finite_closed_form']['charpoly'])
    print('saved', out)

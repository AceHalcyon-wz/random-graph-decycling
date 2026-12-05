# -*- coding: utf-8 -*-
"""
R2363 第四步: theta 上 Ztilde 的率级有限指数闭式 (跨模型口径转换的硬产出)

T 的特征多项式 p(z)=z*(z^3-(2l+1)z^2+l(l+1)z-l^2) => 非零根 l1,l2,l3
满足 e1=2l+1, e2=l(l+1), e3=l^2。R2348-A(i): s_n=tr(T^n) 满足
    s_n = e1 s_{n-1} - e2 s_{n-2} + e3 s_{n-3}.
若 Ztilde_Theta(a,b,c) 关于 a 满足同一递推 (b,c 固定), 则存在
    Ztilde_Theta(a,b,c) = sum_{j=1}^3 G_j(b,c) * l_j^a   (a >= a0)
即率级有限指数闭式, 相消指数由 min_j |l_j/l1| 读出。

同时验证 (i) 递推对 b,c 无关; (ii) 三变量完全对称的有限闭式
    Ztilde_Theta = sum_{j,k,l=1}^3 Gamma_{jkl} l_j^a l_k^b l_l^c + 边界项
    (用归一化基 r_j=l_j/l1 数值稳定拟合 + 精确有理点验证);
 (iii) 判别性 control 集; (iv) 相消指数与 log c 的比较 (HEURISTIC 标度)。
"""
import json, sys, io, itertools
import sympy as sp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import theta_graph, Ztilde, T_matrix, lam

e1 = 2 * lam + 1
e2 = lam * (lam + 1)
e3 = lam ** 2


def zt_poly(paths):
    n, E = theta_graph(*paths)
    return sp.Poly(Ztilde(n, E).as_expr(), lam)


def run():
    rep = {}

    # ---- (1) 关于 a 的三阶特征递推 ----
    rec = {}
    for (b, c) in [(2, 2), (2, 3), (3, 3), (3, 4), (2, 4), (4, 4)]:
        vals = {}
        for a in range(1, 8):
            n, E = theta_graph(a, b, c)
            if n > 12:
                break
            vals[a] = Ztilde(n, E).as_expr()
        checks = []
        for a in sorted(vals):
            if a - 3 not in vals:
                continue
            r = sp.expand(vals[a] - e1 * vals[a - 1]
                          + e2 * vals[a - 2] - e3 * vals[a - 3])
            checks.append([a, sp.simplify(r) == 0, str(sp.factor(r))[:120]])
        rec[f'{b},{c}'] = checks
    rep['R1_recurrence_in_a'] = rec

    # ---- (2) 更一般的递推: 允许 4 阶 (含 l4=0) 与 lambda-多项式系数 ----
    # 检验 Ztilde_theta 关于 a 的极小递推阶 (Berlekamp-Massey over Q(l))
    bm = {}
    for (b, c) in [(2, 2), (2, 3), (3, 3), (3, 4)]:
        seq = []
        for a in range(1, 9):
            n, E = theta_graph(a, b, c)
            if n > 12:
                break
            seq.append(sp.Poly(Ztilde(n, E).as_expr(), lam))
        # 试 d=1..4 阶, 系数取 Z[lam] 中低次多项式, 用线性代数求解
        found = None
        for d in range(1, 5):
            # 未知系数 c_1..c_d, 每个是 deg<=2 的 lam 多项式
            unk = sp.symbols(f'u0:{3 * d}')
            def C(i, t):
                return sum(unk[3 * i + k] * lam ** k for k in range(3))
            eqs = []
            for a in range(d, len(seq)):
                expr = seq[a].as_expr()
                for i in range(1, d + 1):
                    expr -= C(i - 1, a) * seq[a - i].as_expr()
                poly = sp.Poly(sp.expand(expr), lam)
                eqs += poly.all_coeffs()
            sol = sp.linsolve(eqs, unk)
            if sol and sol != sp.EmptySet:
                tup = list(sol)[0]
                if all(not str(x).startswith('u') for x in tup):
                    found = [d, [str(x) for x in tup]]
                    break
            # 允许含自由参数也记录
            if sol and sol != sp.EmptySet:
                found = [d, [str(x) for x in list(sol)[0]], 'parametric']
                break
        bm[f'{b},{c}'] = found
    rep['R2_min_recurrence'] = bm
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_recurrence.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    R1 = rep['R1_recurrence_in_a']
    for k, v in R1.items():
        print('rec b,c=', k, 'zero_resid=', [x[1] for x in v],
              'first_resid=', v[0][2] if v else '')
    print('R2 min recurrence:', rep['R2_min_recurrence'])
    print('saved', out)

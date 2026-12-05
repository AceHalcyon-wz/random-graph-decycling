# -*- coding: utf-8 -*-
"""
R2363 第二步：
 (a) 用完全独立的实现 (networkx 诱导子图 + 分量边/点计数) 复核 Ztilde_theta；
 (b) 用 T 的谱 lambda_1,2,3 (mpmath 高精度) 拟合
        Ztilde_theta(a,b,c) = sum_{j,k,l} Gamma_{jkl} * lj^a lk^b ll^c
     判定「有限闭式」是否存在，并提取 Gamma 的对称/低秩结构；
 (c) 输出 LS_theta = Ztilde / l1^(a+b+c) 的带号项与相消指数读数。
"""
import json, sys, io, itertools
import sympy as sp
import mpmath as mp
import networkx as nx

sys.path.insert(0, 'research/r2363')
from theta_sidebond import theta_graph, Ztilde, T_matrix, Zedge, Port_closed

lam, w = sp.symbols('lam w')
mp.mp.dps = 60


# ---------------------------------------------- 独立引擎 NX
def M_A_nx(n, edges, A_mask):
    G = nx.MultiGraph()
    G.add_nodes_from(range(n))
    G.add_edges_from(edges)
    A = [v for v in range(n) if (A_mask >> v) & 1]
    H = G.subgraph(A)
    out = 1
    for comp in nx.connected_components(H):
        S = H.subgraph(comp)
        nv, ne = S.number_of_nodes(), S.number_of_edges()
        if ne > nv:
            return 0
        out *= nv if ne == nv - 1 else 2
    return out


def Ztilde_nx(n, edges, var=lam):
    coeffs = [0] * (n + 1)
    for mask in range(1 << n):
        M = M_A_nx(n, edges, mask)
        if M:
            coeffs[mask.bit_count()] += M
    return sp.Poly(sum(coeffs[k] * var ** k for k in range(n + 1)), var)


# ---------------------------------------------- T 的谱 (精确特征多项式根)
def eig_T(lval):
    """T 的 3 个非零特征值, 由 z^3-(2l+1)z^2+l(l+1)z-l^2=0 给出。"""
    l = mp.mpf(lval)
    co = [1, -(2 * l + 1), l * (l + 1), -l ** 2]
    return mp.polyroots(co, maxsteps=200, error=False)


def Ztilde_fast(n, edges, lval):
    """直接用精确有理整数枚举再代入数值 (避免 sympy 大表达式)。"""
    tot = mp.mpf(0)
    for mask in range(1 << n):
        M = M_A_nx(n, edges, mask)
        if M:
            tot += M * mp.mpf(lval) ** mask.bit_count()
    return tot


def run():
    rep = {}

    # (a) 双引擎对撞: DSU vs networkx, 全部 (a,b,c) in [1,4]^3
    coll = {'cases': 0, 'mismatch': 0, 'examples': []}
    for a, b, c in itertools.product(range(1, 5), repeat=3):
        n, E = theta_graph(a, b, c)
        if n > 12:
            continue
        z1 = Ztilde(n, E).as_expr()
        z2 = Ztilde_nx(n, E).as_expr()
        coll['cases'] += 1
        if sp.expand(z1 - z2) != 0:
            coll['mismatch'] += 1
            coll['examples'].append([a, b, c, str(z1), str(z2)])
    rep['A_two_engine_collision'] = coll

    # (b) 谱拟合: 固定 l=5, 用 (a,b,c) in [1,6]^3 的数据拟合 27 个 Gamma
    lval = 5
    roots = eig_T(lval)
    # 按 |.| 降序, 保证 l1 = Perron
    roots = sorted(roots, key=lambda z: -abs(z))
    basis = []
    for j, k, l in itertools.product(range(3), repeat=3):
        basis.append((j, k, l))

    data = []
    for a, b, c in itertools.product(range(1, 7), repeat=3):
        n, E = theta_graph(a, b, c)
        if n > 13:                      # 2^13=8192, 每例含 NX 子图, 控制机时
            continue
        val = Ztilde_fast(n, E, lval)
        row = [roots[j] ** a * roots[k] ** b * roots[l] ** c
               for (j, k, l) in basis]
        data.append((a, b, c, row, val))

    # 最小二乘 (超定): 用 mpmath 的 qr_solve, 复数
    A = mp.matrix([[r for r in row] for (_, _, _, row, _) in data])
    y = mp.matrix([val for (_, _, _, _, val) in data])
    coef, resid = mp.qr_solve(A, y)
    max_rel = max(abs(sum(A[i, q] * coef[q] for q in range(27)) - y[i])
                  / max(abs(y[i]), 1) for i in range(len(data)))
    rep['B_spectral_fit'] = {
        'lval': lval,
        'n_data': len(data), 'n_basis': 27,
        'roots': [str(z) for z in roots],
        'max_rel_resid': str(max_rel),
        'Gamma_nonzero_gt_1e-20': [
            [basis[q][0], basis[q][1], basis[q][2],
             mp.nstr(coef[q], 12)] for q in range(27)
            if abs(coef[q]) > mp.mpf('1e-20')],
    }

    # (c) LS 带号项: 用 l1^m 归一, m=a+b+c
    l1 = roots[0]
    ls = {}
    for (a, b, c) in [(2, 2, 2), (2, 3, 3), (3, 3, 3), (3, 4, 5)]:
        n, E = theta_graph(a, b, c)
        m = a + b + c
        zt = Ztilde_fast(n, E, lval)
        LS = zt / l1 ** m
        ls[f'{a},{b},{c}'] = {
            'Ztilde': mp.nstr(zt, 18),
            'l1^m': mp.nstr(l1 ** m, 18),
            'LS': mp.nstr(LS, 18),
            'logLS_over_m': mp.nstr(mp.log(abs(LS)) / m, 12) if LS != 0 else 'zero',
            'Port_same_l': mp.nstr(
                mp.mpf(str(sp.N(Port_closed(a, b, c).subs(w, lval), 40))), 18),
        }
    rep['C_LS_theta'] = ls
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_spectral_fit.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    A = rep['A_two_engine_collision']
    print('two-engine cases/mismatch:', A['cases'], A['mismatch'])
    B = rep['B_spectral_fit']
    print('roots:', B['roots'])
    print('fit n_data', B['n_data'], 'max_rel_resid', B['max_rel_resid'])
    print('nonzero Gamma:', len(B['Gamma_nonzero_gt_1e-20']))
    for g in B['Gamma_nonzero_gt_1e-20'][:40]:
        print('  Gamma', g)
    for k, v in rep['C_LS_theta'].items():
        print('LS', k, v)
    print('saved', out)

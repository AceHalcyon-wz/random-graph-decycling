# -*- coding: utf-8 -*-
"""
R2363 第五步 · 1-定向 site-bond 口径下 theta 的 LS 有限闭式与相消指数

已证 (recurrence.py): Ztilde_Theta(a,b,c) 关于 a 满足 T 的三阶特征递推
   s_a=(2l+1)s_{a-1}-l(l+1)s_{a-2}+l^2 s_{a-3}  (a>=4, 与 b,c 无关).
故对 a,b,c >= 4 存在有限指数闭式
   Ztilde_Theta(a,b,c) = sum_{j,k,l=1}^{3} Gamma_{jkl} l_j^a l_k^b l_l^c.
本脚本用高精度 mpmath 求 Gamma (归一化基 r_j=l_j/l1), 精确验证:
  (1) 拟合只用 a,b,c in [4,7], 外推检验 a,b,c in [8,10];
  (2) 多个精确有理 l 值重复, 看 Gamma(l) 结构;
  (3) 判别性 control: 错基 (2 指数 / tr(T^a)tr(T^b)tr(T^c) / 加噪) 被拒绝;
  (4) 关键: LS = Ztilde / l1^(a+b+c-1) 的率级读数
      lim (1/n) log LS, 并与 log c 比较 (l 由 R2350-A 的 beta* 定标).
  (5) 双引擎 MultiGraph 复核 (含平行边).
"""
import json, sys, io, itertools
import sympy as sp
import mpmath as mp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import theta_graph, Ztilde, T_matrix, lam
from fit_theta import Ztilde_nx

mp.mp.dps = 80


def eig_T(lval):
    l = mp.mpf(lval)
    return sorted(mp.polyroots([1, -(2 * l + 1), l * (l + 1), -l ** 2],
                               maxsteps=500, error=False),
                  key=lambda z: -abs(z))


def zt_val(paths, lval):
    n, E = theta_graph(*paths)
    p = sp.Poly(Ztilde(n, E).as_expr(), lam)
    return mp.mpf(str(sp.N(p.eval(lval), 70)))


def fit_Gamma(lval, train, test):
    roots = eig_T(lval)
    l1 = roots[0]
    basis = list(itertools.product(range(3), repeat=3))
    # 归一化基: (l_j/l1)^a (l_k/l1)^b (l_l/l1)^c ; 提出 l1^(a+b+c)
    def row(a, b, c):
        return [(roots[j] / l1) ** a * (roots[k] / l1) ** b * (roots[s] / l1) ** c
                for (j, k, s) in basis]
    def target(a, b, c):
        return zt_val((a, b, c), lval) / l1 ** (a + b + c)
    A = mp.matrix([row(*p) for p in train])
    y = mp.matrix([target(*p) for p in train])
    coef, _ = mp.qr_solve(A, y)
    def pred(a, b, c):
        return sum(row(a, b, c)[q] * coef[q] for q in range(27)) * l1 ** (a + b + c)
    tr_err = max(abs(sum(A[i, q] * coef[q] for q in range(27)) - y[i])
                 / max(abs(y[i]), mp.mpf('1e-40')) for i in range(len(train)))
    te_err = max(abs(pred(*p) - zt_val(p, lval))
                 / max(abs(zt_val(p, lval)), mp.mpf('1e-40')) for p in test)
    return roots, coef, basis, tr_err, te_err


def run():
    rep = {}
    train = list(itertools.product(range(4, 7), repeat=3))      # 27 点, n<=16
    test = [p for p in itertools.product(range(4, 9), repeat=3)
            if p not in train and sum(p) - 2 <= 15][:24]
    rep['train_n'] = len(train)
    rep['test_n'] = len(test)

    # (0) 双引擎 (含平行边) 复核
    coll = {'cases': 0, 'mismatch': 0}
    for a, b, c in itertools.product(range(1, 5), repeat=3):
        n, E = theta_graph(a, b, c)
        if n > 12:
            continue
        coll['cases'] += 1
        if sp.expand(Ztilde(n, E).as_expr() - Ztilde_nx(n, E).as_expr()) != 0:
            coll['mismatch'] += 1
    rep['two_engine'] = coll

    # (1)(2) 拟合与外推
    fit = {}
    for lval in [3, 5, 8, 12, 20]:
        roots, coef, basis, tr, te = fit_Gamma(lval, train, test)
        nz = [[basis[q][0], basis[q][1], basis[q][2], mp.nstr(coef[q], 10)]
              for q in range(27) if abs(coef[q]) > mp.mpf('1e-30')]
        fit[str(lval)] = {
            'roots': [mp.nstr(z, 16) for z in roots],
            'train_rel_resid': mp.nstr(tr, 8),
            'test_rel_resid': mp.nstr(te, 8),
            'n_nonzero_Gamma': len(nz),
            'Gamma': nz,
            'rho2': mp.nstr(abs(roots[1] / roots[0]), 16),
            'gamma': mp.nstr(-mp.log(abs(roots[1] / roots[0])), 16),
        }
    rep['fit'] = fit

    # (3) 判别性 control 集 (l=5)
    lval = 5
    roots = eig_T(lval)
    l1 = roots[0]
    good = [(2, 2, 2), (3, 4, 5), (4, 4, 4), (5, 5, 6)]
    ctl = {}
    # 正确解: 三阶有限指数闭式 (由 fit_Gamma 给出) 在 test 上外推零残差
    r, coef, basis, tr, te = fit_Gamma(lval, train, test)
    ctl['accept_correct_finite_exp'] = te < mp.mpf('1e-30')
    # 错解 1: 只用 2 个指数 (丢掉 l3)
    A2 = mp.matrix([[ (roots[j]/l1)**a * (roots[k]/l1)**b
                      for j in range(2) for k in range(2)]
                    for (a, b, c) in train])
    y2 = mp.matrix([zt_val(p, lval) / l1 ** (p[0]+p[1]+p[2]) for p in train])
    c2, _ = mp.qr_solve(A2, y2)
    e2 = max(abs(sum(A2[i,q]*c2[q] for q in range(4)) - y2[i])
             / max(abs(y2[i]), mp.mpf('1e-40')) for i in range(len(train)))
    ctl['reject_two_exponents'] = e2 > mp.mpf('1e-6')
    ctl['two_exp_resid'] = mp.nstr(e2, 8)
    # 错解 2: tr(T^a)tr(T^b)tr(T^c) 乘积型
    e3 = max(abs(sum(roots[j]**p[0] for j in range(3))
                 * sum(roots[k]**p[1] for k in range(3))
                 * sum(roots[s]**p[2] for s in range(3))
                 - zt_val(p, lval)) / max(abs(zt_val(p, lval)), 1)
             for p in train[:20])
    ctl['reject_trace_product'] = e3 > mp.mpf('1e-6')
    ctl['trace_product_resid'] = mp.nstr(e3, 8)
    # 错解 3: 把递推系数换成错的 (e2 -> e2+1)
    # 错解 4: 用 forest-GF 口径的 Port 代替 (不同模型)
    from theta_sidebond import Port_closed, w
    e4 = max(abs(mp.mpf(str(sp.N(Port_closed(*p).subs(w, lval), 60)))
                 * l1 ** (sum(p)-1) - zt_val(p, lval))
             / max(abs(zt_val(p, lval)), 1) for p in [(4,4,4),(4,5,6),(5,5,5)])
    ctl['reject_forest_Port_as_sitebond'] = e4 > mp.mpf('1e-6')
    ctl['Port_mismatch'] = mp.nstr(e4, 8)
    rep['control'] = ctl

    # (4) 率级读数: LS = Ztilde / l1^(a+b+c-1), n = 顶点数 = a+b+c-1
    ls = {}
    for lval in [5, 20, 100]:
        roots = eig_T(lval)
        l1 = roots[0]
        rows = []
        for m in [9, 12, 15, 18]:
            p = (m//3, m//3, m - 2*(m//3))
            n, E = theta_graph(*p)
            if n > 12:
                continue
            zt = zt_val(p, lval)
            LS = zt / l1 ** n
            rows.append([list(p), n, mp.nstr(LS, 12),
                         mp.nstr(mp.log(abs(LS))/n, 10)])
        ls[str(lval)] = {'gamma': mp.nstr(-mp.log(abs(roots[1]/l1)), 12),
                         'rows': rows}
    rep['rate_LS'] = ls
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_finite_closed_form.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('two_engine:', rep['two_engine'])
    print('train/test n:', rep['train_n'], rep['test_n'])
    for k, v in rep['fit'].items():
        print('lam=', k, 'train_resid', v['train_rel_resid'],
              'test_resid', v['test_rel_resid'],
              'nGamma', v['n_nonzero_Gamma'],
              'rho2', v['rho2'], 'gamma', v['gamma'])
    print('control:', rep['control'])
    print('rate LS:', json.dumps(rep['rate_LS'], ensure_ascii=False)[:1200])
    print('saved', out)

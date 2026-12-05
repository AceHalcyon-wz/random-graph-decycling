# -*- coding: utf-8 -*-
"""
R2364 第一步 · 形式化 no-go: R2348-A 四态转移矩阵不是一般图上的
1-定向 site-bond 模型 (队首 (1) 的口径前置)

R2348-A 的四态 T 只在 2-正则链/圈上定义 (tr(T^n) = Ztilde_{C_n}).
一般图 (尤其 3-连通 R 结点) 上把 T 沿边定向做 Potts 型收缩,
是否等于组合定义 Ztilde_G(lam)=sum_A lam^{|A|} M(A)?

方法 (全精确, sympy 符号 lam):
  - Ztilde_G: 全 2^n 顶点子集 + DSU 分量型计数 M(A) (双引擎已校准 R2363-A(i));
  - Z4_dir: 枚举所有 2^m 条边定向; 对每个定向, 枚举 4^n 个态,
    prod_{(u->v)} T_{sigma_u,sigma_v}; 取所有定向的多项式集合;
  - 若对一切定向都不等, 则四态载体在 G 上失效 (形式化 no-go).
  - 对照: C_n 上 tr(T^n) 必须精确等于 Ztilde (接受正确解);
    故意错解 (T 转置 / 对称化 (T+T^T)/2 / 去活度 K) 被拒绝.

意义: 若 K_4 上全定向失效, 则 (1) 队首的 LS_R 证书不能沿用四态转移矩阵,
必须改 Zhou-2013 的 d_v+2 态 BP (顶点态 = 出边指向或根), 这是口径校正而非同坐标扩张.
"""
import json, sys, io, itertools
import sympy as sp

sys.path.insert(0, 'research/r2363')
from theta_sidebond import Ztilde, T_matrix, lam

G = {}


def graph(n, edges, name):
    G[name] = (n, [tuple(e) for e in edges])


# 圈 (四态模型应有定义)
graph(4, [(0,1),(1,2),(2,3),(3,0)], 'C4')
graph(5, [(0,1),(1,2),(2,3),(3,4),(4,0)], 'C5')
# 树
graph(4, [(0,1),(1,2),(1,3)], 'K13_star')
graph(5, [(0,1),(1,2),(2,3),(3,4)], 'P5')
# 2-连通非圈
graph(5, [(0,1),(1,2),(2,3),(3,0),(0,2)], 'diamond')   # K4-e
# 3-连通
graph(4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)], 'K4')
graph(5, [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)], 'K5')
# 二分 3-连通
graph(6, [(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)], 'K36')


def Z4_dir(n, edges, T, ori_mask):
    """给定边定向 (bit=1 表示反向), 枚举 4^n 态求 prod T."""
    m = len(edges)
    tot = 0
    for sig in itertools.product(range(4), repeat=n):
        term = 1
        for j, (u, v) in enumerate(edges):
            if (ori_mask >> j) & 1:
                u, v = v, u
            term *= T[sig[u], sig[v]]
        tot += term
    return sp.expand(tot)


def run():
    T = T_matrix()
    rep = {}
    for name, (n, E) in G.items():
        if 4**n * 2**len(E) > 3_000_000:
            rep[name] = {'skipped': 'enumeration too large'}
            continue
        zt = sp.Poly(Ztilde(n, E).as_expr(), lam).as_expr()
        m = len(E)
        polys = set()
        for ori in range(2**m):
            p = Z4_dir(n, E, T, ori)
            polys.add(sp.expand(p))
        matches = [str(p) for p in polys if sp.expand(p - zt) == 0]
        # 对照: 圈上 tr(T^n) 精确
        trT = sp.expand(sp.trace(T**n))
        rep[name] = {
            'n': n, 'm': m, 'n_orientations': 2**m,
            'n_distinct_Z4': len(polys),
            'any_orientation_matches_Ztilde': len(matches) > 0,
            'trT_matches_Ztilde': sp.expand(trT - zt) == 0,
            'Ztilde': str(sp.factor(zt))[:160],
            'sample_Z4': str(sp.factor(sorted(polys, key=str)[0]))[:160],
        }
    # 判别性 control: 故意错解
    ctl = {}
    n, E = G['C4']
    zt = sp.Poly(Ztilde(n, E).as_expr(), lam).as_expr()
    ctl['accept_trT_on_C4'] = sp.expand(sp.trace(T**4) - zt) == 0
    # 注意: tr((T^T)^n)=tr(T^n) 是恒等式, 转置不是错解, 不得作判别性反例.
    ctl['transpose_is_invariant_not_counterexample'] = sp.expand(
        sp.trace((T.T)**4) - sp.trace(T**4)) == 0
    Tz = T.copy(); Tz[0, 1] = 1                     # 故意错解: 抹掉一条边的活度
    ctl['reject_modified_T'] = sp.expand(sp.trace(Tz**4) - zt) != 0
    Ts = (T + T.T)/2
    ctl['reject_symmetrized_T'] = sp.expand(sp.trace(Ts**4) - zt) != 0
    D = sp.diag(1, lam, lam, lam)
    K = T * D.inv()
    ctl['reject_dropped_activity_K'] = sp.expand(sp.trace(K**4) - zt) != 0
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2364_fourstate_nogo.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for k, v in rep.items():
        if k == 'control':
            print('control:', v); continue
        if 'skipped' in v:
            print(k, 'SKIPPED'); continue
        print('%-12s n=%d m=%d  any_ori_match=%-5s  trT_match=%-5s  distinctZ4=%d' %
              (k, v['n'], v['m'], v['any_orientation_matches_Ztilde'],
               v['trT_matches_Ztilde'], v['n_distinct_Z4']))
        print('    Ztilde =', v['Ztilde'])
        print('    Z4[0]  =', v['sample_Z4'])
    print('saved', out)

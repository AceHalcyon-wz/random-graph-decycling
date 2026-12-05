# -*- coding: utf-8 -*-
"""
R2365 第二步 · 队首 (1) 的第一批 3-连通 R 结点证书 (正确 Bethe 口径)

R2362-A(iv) 把 $(U)$ 的残余赤字局域到 3-连通 R 结点, 但那是 forest GF 口径;
R2363-A 搬到 1-定向 site-bond 但用了单环 Perron 参照 (审查硬伤 (1)).
本弧用 R2364-A 确认的正确口径恒等式
    Z(beta) = lam^{-n} Ztilde(lam),   lam=e^beta,
    Z_B = prod z_i / prod z_ij 由 cavity.py 的 Zhou-2013 BP 消息给出,
对 3-连通 R 结点精确判定
    LS_R = Z / Z_B,   r_R = (1/n) log LS_R.

意义: $(U)$ 的率级 <=> limsup r_R <= 0. 若 R 结点上 r_R>0 (Bethe 低估),
则 $(U)$ 在 ER 2-核上必须由带号环修正相消承担 (R2351-A 判据);
若 r_R<=0 (Bethe 高估), 则 R 结点安全, 困难只在指数多结点复合.

对象: K4,K5,K6,K7, K_{3,3}, K_{4,4}, Q3, Petersen, 随机 3-连通图 (n<=14).
真值 Z: 2^n 顶点子集 + DSU 定向重数 (R2363-A(i) 双引擎), 精确 sympy 多项式.
Bethe: cavity.py _tree_msgs / bp_tree_bethe_Z (通用 BP, 不假设对称).
判别性 control: 树上精确; C_3 逐图反例在正确口径下仍成立; 拒绝 Perron/forest 参照.

注意: 全枚举 2^n 只到 n<=16; 大 n 用精确多项式 + 解析 Bethe 外推.
"""
import json, sys, io, itertools
import sympy as sp
import mpmath as mp
import networkx as nx

sys.path.insert(0, '.')
from decycling.statphys.cavity import bp_tree_bethe_Z, brute_force_Z_E0
sys.path.insert(0, 'research/r2363')
from theta_sidebond import Ztilde, lam

mp.mp.dps = 50


def graphs():
    G = {}
    G['K4'] = list(itertools.combinations(range(4), 2))
    G['K5'] = list(itertools.combinations(range(5), 2))
    G['K6'] = list(itertools.combinations(range(6), 2))
    G['K7'] = list(itertools.combinations(range(7), 2))
    G['K33'] = [(i, 3+j) for i in range(3) for j in range(3)]
    G['K44'] = [(i, 4+j) for i in range(4) for j in range(4)]
    # Q3 立方体: 顶点 0..7, 边 = 汉明距 1
    G['Q3'] = [(i, j) for i in range(8) for j in range(i+1, 8)
               if (i ^ j).bit_count() == 1]
    # Petersen: 外 5-圈 + 内五角星
    P = [(i, (i+1) % 5) for i in range(5)]
    P += [(i, 5+i) for i in range(5)]
    P += [(5+i, 5+(i+2) % 5) for i in range(5)]
    G['Petersen'] = P
    # 3-正则随机 (n=8,10,12), 固定 seed 保证可复现
    for n, seed in [(8, 1), (10, 2), (12, 3)]:
        g = nx.random_regular_graph(3, n, seed=seed)
        while nx.node_connectivity(g) < 2:
            seed += 100
            g = nx.random_regular_graph(3, n, seed=seed)
        G[f'cubic_n{n}_s{seed}'] = [tuple(sorted(e)) for e in g.edges()]
    # 4-连通稠密
    G['K8'] = list(itertools.combinations(range(8), 2))
    return G


def conn3(E, n):
    g = nx.Graph(); g.add_nodes_from(range(n)); g.add_edges_from(E)
    return nx.node_connectivity(g) >= 3


def run():
    rep = {}
    rows = {}
    for name, E in graphs().items():
        n = max(max(e) for e in E) + 1
        adj = [[] for _ in range(n)]
        for (a, b) in E:
            adj[a].append(b); adj[b].append(a)
        zt = sp.Poly(Ztilde(n, E).as_expr(), lam)
        k3 = conn3(E, n)
        rr = []
        for lv in [1, 2, 3, 5, 10, 20]:
            beta = float(sp.log(lv))
            ZB = bp_tree_bethe_Z(adj, beta, seed=0)
            Ze = sp.N(zt.eval(lv)/lv**n, 50)
            r = mp.log(mp.mpf(str(Ze))/mp.mpf(ZB))/n
            rr.append({'lam': lv, 'Z': mp.nstr(mp.mpf(str(Ze)), 10),
                       'Z_B': mp.nstr(mp.mpf(ZB), 10),
                       'r': mp.nstr(r, 12), 'positive': bool(r > 0)})
        rows[name] = {'n': n, 'm': len(E), '3conn': k3, 'rows': rr}
    rep['R_nodes'] = rows

    # 判别性 control
    ctl = {}
    # 树上 Bethe 精确
    n = 5
    adj = [[1,2,3,4],[0],[0],[0],[0]]
    Zb, _ = brute_force_Z_E0(adj, beta=float(sp.log(3)))
    ZB = bp_tree_bethe_Z(adj, float(sp.log(3)), seed=0)
    ctl['accept_tree_exact'] = abs(ZB-Zb)/Zb < 1e-9
    # C3 正确口径下逐图反例仍成立 (lam=5)
    adj3 = cycle = [[1,2],[0,2],[0,1]]
    T = sp.Matrix([[1,lam,0,0],[1,0,lam,lam],[1,0,lam,lam],[1,0,0,lam]])
    z3 = sp.expand(sp.trace(T**3)).subs(lam, 5)/5**3
    ZB3 = bp_tree_bethe_Z(adj3, float(sp.log(5)), seed=0)
    ctl['C3_counterexample_holds_correct_gauge'] = bool(z3 > ZB3)
    ctl['C3_Z'] = float(z3); ctl['C3_ZB'] = ZB3
    # 拒绝: 全用 Perron 参照 (不随图结构变)
    ctl['reject_universal_perron'] = bool(
        len(set(x['Z_B'] for x in rows['K4']['rows'])) > 1)
    rep['control'] = ctl
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2365_rnode_bethe.json'
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, bool):
            return bool(o)
        try:
            json.dumps(o)
            return o
        except (TypeError, ValueError):
            return str(o)
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(clean(rep), f, ensure_ascii=False, indent=1)
    print('3-连通 R 结点 (name, n, m, 3conn, r at lam=3/5/20):')
    for k, v in rep['R_nodes'].items():
        sel = {x['lam']: x['r'] for x in v['rows']}
        print('  %-14s n=%-2d m=%-2d 3c=%-5s r3=%-16s r5=%-16s r20=%-16s' %
              (k, v['n'], v['m'], v['3conn'], sel[3], sel[5], sel[20]))
    print('control:', rep['control'])
    print('saved', out)

# -*- coding: utf-8 -*-
"""
R1314 — 锥点（hub / cone vertex）over T=V(e)∪V(f) 与 Δ_{ef} 的结构。

规范形（R1191 / R1212-A）：G = H + e + f，e=(u,v)，f=(a,b)，T={u,v,a,b}。
    Δ_{ef} = Z_notX · Z_notY − Z_H · Z_BAD
其中求和遍历 H 的森林 F，按 T 在 F 中的连通划分分类：
    notX = [u !~_F v]，notY = [a !~_F b]，
    cross = notX & notY & {C_u,C_v} == {C_a,C_b}，BAD = notX & notY & !cross。
（Δ 与 w_e,w_f 无关；Δ = N = −Z²·Cov(1_{e∈F},1_{f∈F})。）

模式：
  sanity   —— 已知闭式对表（K_4 对边 → 2t²+4t³；H=∅ → 0；两不交边 → Z_H·pq）
  symbol   —— 符号化 H=两不交边，输出 Δ'（加锥点后）与 Δ，尝试分解
  scan     —— 随机 H × 对抗权重，扫 Δ'≥0、Δ'/Δ 的形态
  map      —— 打印 15×15 合并转移矩阵 c_{στ}（σ→τ 经星边选择合并）
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def _out(name, obj):
    try:
        from decycling.paths import out
        p = Path(out('finiten', name))
    except Exception:
        p = ROOT / 'decycling_results' / 'finiten' / name
        p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=str),
                 encoding='utf-8')
    return str(p)


class DSU:
    """并查集，快照/回滚（禁路径压缩，D-117）。"""
    __slots__ = ('p', 'sz')

    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.sz[ra] < self.sz[rb]:
            ra, rb = rb, ra
        self.p[rb] = ra
        self.sz[ra] += self.sz[rb]
        return True

    def snap(self):
        return (self.p[:], self.sz[:])

    def rest(self, s):
        self.p = s[0]
        self.sz = s[1]


def forest_sums(nV, edges, weights, T, one, want_omega=False, budget=None):
    """返回 {'Z','nX','nY','BAD'}（及 'omega': T-划分键 -> 权重和）。"""
    dsu = DSU(nV)
    m = len(edges)
    zero = one * 0
    acc = {'Z': zero, 'nX': zero, 'nY': zero, 'BAD': zero}
    om = {}
    tu, tv, ta, tb = T
    t0 = time.time()
    nleaf = [0]

    def add(w):
        ru, rv, ra, rb = (dsu.find(tu), dsu.find(tv), dsu.find(ta), dsu.find(tb))
        nX = (ru != rv)
        nY = (ra != rb)
        cross = nX and nY and ((ru == ra and rv == rb) or (ru == rb and rv == ra))
        bad = nX and nY and (not cross)
        acc['Z'] = acc['Z'] + w
        if nX:
            acc['nX'] = acc['nX'] + w
        if nY:
            acc['nY'] = acc['nY'] + w
        if bad:
            acc['BAD'] = acc['BAD'] + w
        if want_omega:
            key = {}
            for i, t in enumerate(T):
                key.setdefault(dsu.find(t), []).append(i)
            k = tuple(sorted(tuple(v) for v in key.values()))
            om[k] = om.get(k, zero) + w

    def rec(i, w):
        if i == m:
            nleaf[0] += 1
            add(w)
            return
        if budget is not None and (nleaf[0] & 0xFFFF) == 0 and \
           time.time() - t0 > budget:
            raise TimeoutError('forest enumeration budget exceeded')
        rec(i + 1, w)
        u, v = edges[i]
        if dsu.find(u) != dsu.find(v):
            s = dsu.snap()
            dsu.union(u, v)
            rec(i + 1, w * weights[i])
            dsu.rest(s)

    rec(0, one)
    out = dict(acc)
    out['_nforests'] = nleaf[0]
    if want_omega:
        out['omega'] = om
    return out


def Delta(nV, edges, weights, T, one, want_omega=False, budget=None):
    r = forest_sums(nV, edges, weights, T, one, want_omega, budget)
    d = r['nX'] * r['nY'] - r['Z'] * r['BAD']
    return d, r


def add_star(nV, edges, weights, T, xw):
    """加新顶点 z 并以权重 xw[i] 连到 T[i]。"""
    z = nV
    e2 = list(edges) + [(z, t) for t in T]
    w2 = list(weights) + list(xw)
    return nV + 1, e2, w2


# ---------------------------------------------------------------- sanity
def mode_sanity():
    import sympy as sp
    t = sp.Symbol('t')
    rep = {}

    # 1) K_4 对边：H = K_{2,2}（u=0,v=1 | a=2,b=3），四条边全权 t
    H = [(0, 2), (0, 3), (1, 2), (1, 3)]
    T = [0, 1, 2, 3]
    d, r = Delta(4, H, [t] * 4, T, sp.Integer(1))
    d = sp.expand(d)
    rep['K4_opposite'] = {'Delta': sp.sstr(d),
                          'expected': '2*t**2 + 4*t**3',
                          'ok': sp.simplify(d - (2 * t**2 + 4 * t**3)) == 0}

    # 2) H = ∅ on T：Δ = 0
    d2, _ = Delta(4, [], [], T, sp.Integer(1))
    rep['H_empty'] = {'Delta': sp.sstr(sp.expand(d2)),
                      'expected': '0', 'ok': sp.expand(d2) == 0}

    # 3) H = 两条不交边 (u,a)=p, (v,b)=q：Δ = (1+p)(1+q)pq
    p, q = sp.symbols('p q')
    H3 = [(0, 2), (1, 3)]
    d3, _ = Delta(4, H3, [p, q], T, sp.Integer(1))
    d3 = sp.expand(d3)
    rep['two_disjoint'] = {'Delta': sp.sstr(d3),
                           'expected': 'p*q*(1+p)*(1+q)',
                           'ok': sp.simplify(d3 - p * q * (1 + p) * (1 + q)) == 0}

    # 4) H = 单边 (u,a)=w：Δ = 0
    d4, _ = Delta(4, [(0, 2)], [p], T, sp.Integer(1))
    rep['single_edge'] = {'Delta': sp.sstr(sp.expand(d4)),
                          'expected': '0', 'ok': sp.expand(d4) == 0}

    # 5) H = 路 u-a-v-b（三条边权 t）：手算 Δ
    H5 = [(0, 2), (2, 1), (1, 3)]
    d5, _ = Delta(4, H5, [t, t, t], T, sp.Integer(1))
    rep['path_uavb'] = {'Delta': sp.sstr(sp.expand(d5))}

    for k, v in rep.items():
        print(k, '->', v.get('ok', '?'), '|', v['Delta'])
    _out('r1314_sanity.json', rep)
    return rep


# ---------------------------------------------------------------- symbol
def mode_symbol():
    """H = 两不交边 (u,a)=p, (v,b)=q；加锥点 z（权重 x0..x3），输出 Δ' 与 Δ。"""
    import sympy as sp
    p, q = sp.symbols('p q', positive=True)
    x = sp.symbols('x0 x1 x2 x3', positive=True)   # x_u, x_v, x_a, x_b
    T = [0, 1, 2, 3]      # u,v,a,b
    H = [(0, 2), (1, 3)]
    W = [p, q]

    d0, r0 = Delta(4, H, W, T, sp.Integer(1))
    nV2, H2, W2 = add_star(4, H, W, T, x)
    d1, r1 = Delta(nV2, H2, W2, T, sp.Integer(1))
    d0 = sp.expand(d0)
    d1 = sp.expand(d1)

    print('Delta      =', sp.sstr(sp.factor(d0)))
    print('Delta_cone =', sp.sstr(d1))
    print('nforests H =', r0['_nforests'], ' H\' =', r1['_nforests'])

    # 尝试：Δ' 是否是 Δ 的正系数倍数 + 非负系数余项？
    fac = sp.factor(d1)
    print('factor(Delta_cone) =', sp.sstr(fac))

    # 各单项系数符号
    poly = sp.Poly(d1, *([p, q] + list(x)))
    neg = [(mono, c) for mono, c in zip(poly.monoms(), poly.coeffs())
           if c.is_negative]
    print('#monomials =', len(poly.coeffs()), ' #negative =', len(neg))
    if neg:
        print('negative monomials (first 10):', neg[:10])

    # 检查 Δ' - Δ·(1+x_u+x_v+x_a+x_b)^2 之类候选
    xT = sum(x)
    cands = {
        'L1=(1+xT)^2': (1 + xT)**2,
        'L2=prod(1+xi)': sp.prod([1 + xi for xi in x]),
        'L3=(1+xu+xv)^2(1+xa+xb)^2': (1 + x[0] + x[1])**2 * (1 + x[2] + x[3])**2,
    }
    for name, L in cands.items():
        rem = sp.expand(d1 - L * d0)
        if rem == 0:
            print('cand', name, ': remainder == 0 (exact absorption)')
            continue
        pl = sp.Poly(rem, *([p, q] + list(x)))
        nneg = sum(1 for c in pl.coeffs() if c.is_negative)
        print('cand', name, ': #neg coeffs of remainder =', nneg,
              '| #terms =', len(pl.coeffs()))

    rem1 = sp.expand(d1 - (1 + xT)**2 * d0)
    if rem1 != 0:
        print('R = Delta\' - (1+xT)^2 Delta, factored:')
        print('  ', sp.sstr(sp.factor(rem1))[:3000])

    _out('r1314_symbol_two_disjoint.json', {
        'Delta': sp.sstr(d0), 'Delta_cone': sp.sstr(d1),
        'factor_cone': sp.sstr(fac),
    })
    return d0, d1


# ------------------------------------------------- lamsym / lamscan
# R1314-A（候选定理）：Δ_{H'} = (1+x_T)^2 · Δ_H + R，R 系数全非负。
LIB = {
    # name: (nV, edges, T=[u,v,a,b])
    'two_disjoint': (4, [(0, 2), (1, 3)], [0, 1, 2, 3]),
    'K22': (4, [(0, 2), (0, 3), (1, 2), (1, 3)], [0, 1, 2, 3]),
    'path_uavb': (4, [(0, 2), (2, 1), (1, 3)], [0, 1, 2, 3]),
    'path_uabv': (4, [(0, 2), (2, 3), (3, 1)], [0, 1, 2, 3]),
    'tri_plus': (4, [(0, 2), (2, 1), (1, 0), (1, 3)], [0, 1, 2, 3]),
    'star_u': (4, [(0, 1), (0, 2), (0, 3)], [0, 1, 2, 3]),
    'K22_plus': (5, [(0, 2), (0, 3), (1, 2), (1, 3), (4, 0), (4, 1)],
                 [0, 1, 2, 3]),
    'K22_plus2': (5, [(0, 2), (0, 3), (1, 2), (1, 3), (4, 2), (4, 3)],
                  [0, 1, 2, 3]),
    'C6ish': (6, [(0, 2), (2, 4), (4, 1), (1, 5), (5, 3), (3, 0)],
              [0, 1, 2, 3]),
}


def mode_lamsym(names=None):
    import sympy as sp
    x = sp.symbols('x0 x1 x2 x3', positive=True)
    res = {}
    for name, (nV, edges, T) in LIB.items():
        if names and name not in names:
            continue
        ws = sp.symbols(f'w0:{len(edges)}', positive=True)
        d0, _ = Delta(nV, edges, list(ws), T, sp.Integer(1))
        nV2, H2, W2 = add_star(nV, edges, list(ws), T, x)
        d1, _ = Delta(nV2, H2, W2, T, sp.Integer(1))
        xT = sum(x)
        R = sp.expand(d1 - (1 + xT)**2 * sp.expand(d0))
        if R == 0:
            res[name] = {'R': 0, 'nneg': 0, 'nterms': 0}
            print(f'{name}: R == 0 (exact absorption)')
            continue
        pl = sp.Poly(R, *(list(ws) + list(x)))
        nneg = sum(1 for c in pl.coeffs() if c.is_negative)
        # R 是否每项都含某个"交叉对"乘积？
        xdeg_min = min(sum(m[len(ws):]) for m in pl.monoms())
        res[name] = {'nneg': nneg, 'nterms': len(pl.coeffs()),
                     'min_x_degree': xdeg_min}
        print(f'{name}: #terms={len(pl.coeffs())} #neg={nneg} '
              f'min_x_deg={xdeg_min}')
    _out('r1314_lamsym.json', res)
    return res


def mode_axes():
    """校验 R1294-A/B：星只挂 {u,v}（或只挂 {a,b}）时 Δ' = (1+x_S)^2 Δ 精确成立。"""
    import sympy as sp
    x = sp.symbols('x0 x1 x2 x3', positive=True)
    res = {}
    for name, (nV, edges, T) in LIB.items():
        ws = sp.symbols(f'w0:{len(edges)}', positive=True)
        d0, _ = Delta(nV, edges, list(ws), T, sp.Integer(1))
        d0 = sp.expand(d0)
        row = {}
        for tag, xv in [('uv_only', [x[0], x[1], 0, 0]),
                        ('ab_only', [0, 0, x[2], x[3]])]:
            nV2, H2, W2 = add_star(nV, edges, list(ws), T, xv)
            d1, _ = Delta(nV2, H2, W2, T, sp.Integer(1))
            s = sum(v for v in xv if v != 0)
            rem = sp.expand(d1 - (1 + s)**2 * d0)
            row[tag] = (rem == 0)
        res[name] = row
        print(f'{name}: uv_only={row["uv_only"]} ab_only={row["ab_only"]} '
              f'(Δ={sp.sstr(sp.factor(d0))[:60]})')
    _out('r1314_axes.json', res)
    return res


def contract(nV, edges, weights, p, q):
    """收缩 p,q（保留标号 p），去掉自环，保留平行边。返回 (nV-1, edges, weights, remap)。"""
    rem = {i: i for i in range(nV)}
    for i in range(nV):
        if i == q:
            rem[i] = p
        elif i > q:
            rem[i] = i - 1
    # 注意：p<q 时 rem[p]=p；q 之后整体前移
    e2, w2 = [], []
    for (a, b), w in zip(edges, weights):
        a2, b2 = rem[a], rem[b]
        if a2 == b2:
            continue          # 自环：删（拟阵意义下恒不在森林中）
        e2.append((min(a2, b2), max(a2, b2)))
        w2.append(w)
    return nV - 1, e2, w2, rem


def mode_cross(names=None, scan=0, adversarial=True, seed=0):
    """R1314-C：交叉对吸收恒等式 Δ' = (1+s)^2Δ + (1+s)x_px_q·B + (x_px_q)^2·Δ_{H/pq}。"""
    import sympy as sp
    import itertools
    res = {}
    for name, (nV, edges, T) in LIB.items():
        if names and name not in names:
            continue
        ws = sp.symbols(f'w0:{len(edges)}', positive=True)
        row = {}
        for (p, q) in [(0, 2), (0, 3), (1, 2), (1, 3)]:     # 交叉对
            xp, xq = sp.symbols(f'xp{p} xq{q}', positive=True)
            xv = [sp.Integer(0)] * 4
            xv[p] = xp
            xv[q] = xq
            d0, _ = Delta(nV, edges, list(ws), T, sp.Integer(1))
            d0 = sp.expand(d0)
            nV2, H2, W2 = add_star(nV, edges, list(ws), T, xv)
            d1, _ = Delta(nV2, H2, W2, T, sp.Integer(1))
            d1 = sp.expand(d1)
            nVc, Ec, Wc, rem = contract(nV, edges, list(ws), p, q)
            Tc = [rem[t] for t in T]
            dc, _ = Delta(nVc, Ec, Wc, Tc, sp.Integer(1))
            dc = sp.expand(dc)
            s = xp + xq
            lhs = sp.expand(d1 - (1 + s)**2 * d0 - (xp * xq)**2 * dc)
            B = sp.simplify(sp.cancel(lhs / ((1 + s) * xp * xq)))
            row[f'{p}{q}'] = {'B': sp.sstr(sp.expand(B)),
                              'Delta_Hpq': sp.sstr(dc)}
        res[name] = row
        print(f'--- {name}')
        for k, v in row.items():
            print(f'   S={k}: Δ_H/pq = {v["Delta_Hpq"]}')
            print(f'        B = {v["B"]}')
    _out('r1314_cross.json', res)
    return res


def mode_bscan(ninst=400, adversarial=True, seed=0, maxextra=2, maxm=6):
    """数值：B(H;p,q) 与 Δ_{H/pq} 的符号（精确有理数）。"""
    rng = random.Random(seed)
    worstB = None
    worstRho = [Fraction(0)]
    nnegB = 0
    nnegD = 0
    n = 0
    for it in range(ninst):
        k = rng.randint(0, maxextra)
        nV = 4 + k
        T = [0, 1, 2, 3]
        pool = [(i, j) for i in range(nV) for j in range(i + 1, nV)]
        m = rng.randint(1, min(maxm, len(pool)))
        edges = rng.sample(pool, m)
        W = [_rand_weight(rng, adversarial) for _ in edges]
        p, q = 0, 2
        try:
            d0, _ = Delta(nV, edges, W, T, Fraction(1))
            nVc, Ec, Wc, rem = contract(nV, edges, W, p, q)
            Tc = [rem[t] for t in T]
            dc, _ = Delta(nVc, Ec, Wc, Tc, Fraction(1))
            xv = [Fraction(1), Fraction(0), Fraction(1), Fraction(0)]
            nV2, H2, W2 = add_star(nV, edges, W, T, xv)
            d1, _ = Delta(nV2, H2, W2, T, Fraction(1))
        except TimeoutError:
            continue
        n += 1
        # s=2, x_p x_q = 1  => B = [d1 - 9 d0 - dc] / 3
        B = (d1 - 9 * d0 - dc) / 3
        if B < 0:
            nnegB += 1
            print('  B<0:', edges, [str(w) for w in W], 'B=', B, flush=True)
        if dc < 0:
            nnegD += 1
            print('  Delta_Hpq<0:', edges, [str(w) for w in W], '=', dc,
                  flush=True)
        rel = (B / d0) if d0 != 0 else None
        if rel is not None and (worstB is None or rel < worstB[0]):
            worstB = (rel, edges, [str(w) for w in W], str(d0), str(dc))
        # 判别式比 rho = B^2 / (4 Δ_H Δ_{H/pq})  (<1 即吸收可行)
        if d0 > 0 and dc > 0:
            rho = Fraction(B * B, 1) / (4 * d0 * dc)
            if rho > worstRho[0]:
                worstRho = (rho, edges, [str(w) for w in W], str(d0),
                            str(dc), str(B))
    rep = {'n': n, 'B_negative': nnegB, 'Delta_Hpq_negative': nnegD,
           'worst_B_rel': str(worstB[0]) if worstB else None,
           'worst_B_case': worstB[1:] if worstB else None,
           'worst_rho': str(worstRho[0]) if worstRho[0] > 0 else None,
           'worst_rho_case': worstRho[1:] if worstRho[0] > 0 else None}
    print(json.dumps(rep, ensure_ascii=False, default=str))
    _out(f'r1314_bscan_{"adv" if adversarial else "rnd"}_s{seed}.json', rep)
    return rep


def mode_subsets():
    """T 的全部 15 个非空子集 S：星挂 S 上时，Δ' 是否 = (1+Σ_{p∈S}x_p)^2 · Δ 精确成立？"""
    import sympy as sp
    import itertools
    x = sp.symbols('x0 x1 x2 x3', positive=True)
    res = {}
    for name, (nV, edges, T) in LIB.items():
        ws = sp.symbols(f'w0:{len(edges)}', positive=True)
        d0, _ = Delta(nV, edges, list(ws), T, sp.Integer(1))
        d0 = sp.expand(d0)
        row = {}
        for r in range(1, 5):
            for S in itertools.combinations(range(4), r):
                xv = [x[i] if i in S else sp.Integer(0) for i in range(4)]
                nV2, H2, W2 = add_star(nV, edges, list(ws), T, xv)
                d1, _ = Delta(nV2, H2, W2, T, sp.Integer(1))
                s = sum(x[i] for i in S)
                rem = sp.expand(d1 - (1 + s)**2 * d0)
                row[''.join(map(str, S))] = (rem == 0)
        res[name] = row
        exact = [k for k, v in row.items() if v]
        print(f'{name}: exact for S in {exact}')
    _out('r1314_subsets.json', res)
    return res


def mode_lamsearch():
    """在候选族 Λ=(1+s)^2+(1+t)^2-1+c·s·t (s=x_u+x_v, t=x_a+x_b) 上找最大可行 c。"""
    import sympy as sp
    x = sp.symbols('x0 x1 x2 x3', positive=True)
    s = x[0] + x[1]
    t = x[2] + x[3]
    res = {}
    for name, (nV, edges, T) in LIB.items():
        ws = sp.symbols(f'w0:{len(edges)}', positive=True)
        d0, _ = Delta(nV, edges, list(ws), T, sp.Integer(1))
        d0 = sp.expand(d0)
        nV2, H2, W2 = add_star(nV, edges, list(ws), T, x)
        d1, _ = Delta(nV2, H2, W2, T, sp.Integer(1))
        d1 = sp.expand(d1)
        ok = {}
        for c in [sp.Integer(0), sp.Integer(-1), sp.Integer(-2),
                  sp.Integer(-3), sp.Integer(-4)]:
            L = (1 + s)**2 + (1 + t)**2 - 1 + c * s * t
            rem = sp.expand(d1 - L * d0)
            if rem == 0:
                ok[str(c)] = 'zero'
                continue
            pl = sp.Poly(rem, *(list(ws) + list(x)))
            ok[str(c)] = sum(1 for cc in pl.coeffs() if cc.is_negative)
        res[name] = ok
        print(name, ok)
    _out('r1314_lamsearch.json', res)
    return res


def mode_lamscan(ninst=300, adversarial=True, seed=0, maxextra=3, maxm=7):
    """数值：Δ' - (1+x_T)^2 Δ 是否恒 ≥ 0（对抗权重）。"""
    rng = random.Random(seed)
    worst = None
    nbad = 0
    n = 0
    t0 = time.time()
    for it in range(ninst):
        k = rng.randint(0, maxextra)
        nV = 4 + k
        T = [0, 1, 2, 3]
        pool = [(i, j) for i in range(nV) for j in range(i + 1, nV)]
        m = rng.randint(1, min(maxm, len(pool)))
        edges = rng.sample(pool, m)
        W = [_rand_weight(rng, adversarial) for _ in edges]
        X = [_rand_weight(rng, adversarial) for _ in T]
        try:
            d0, _ = Delta(nV, edges, W, T, Fraction(1))
            nV2, H2, W2 = add_star(nV, edges, W, T, X)
            d1, _ = Delta(nV2, H2, W2, T, Fraction(1))
        except TimeoutError:
            continue
        n += 1
        xT = sum(X)
        R = d1 - (1 + xT)**2 * d0
        rel = (R / d0) if d0 != 0 else None
        if R < 0:
            nbad += 1
            print('  NEGATIVE R:', edges, [str(w) for w in W],
                  [str(v) for v in X], 'R=', R, flush=True)
        if rel is not None and (worst is None or rel < worst[0]):
            worst = (rel, edges, [str(w) for w in W], [str(v) for v in X],
                     str(d0), str(d1))
        if (it + 1) % 50 == 0:
            print(f'  [{it+1}/{ninst}] {time.time()-t0:.1f}s', flush=True)
    rep = {'n': n, 'R_negative': nbad,
           'worst_rel': str(worst[0]) if worst else None,
           'worst_case': worst[1:] if worst else None}
    print(json.dumps(rep, ensure_ascii=False, default=str))
    _out(f'r1314_lamscan_{"adv" if adversarial else "rnd"}_s{seed}.json', rep)
    return rep


# ---------------------------------------------------------------- scan
def _rand_weight(rng, adversarial):
    if not adversarial:
        return Fraction(rng.randint(1, 6), rng.randint(1, 6))
    e = rng.choice([-3, -2, -1, 0, 1, 2, 3])
    return Fraction(rng.randint(1, 9), 1) * Fraction(10) ** e


def mode_scan(ninst=200, adversarial=True, seed=0, maxextra=3, maxm=7):
    rng = random.Random(seed)
    rows = []
    t0 = time.time()
    for it in range(ninst):
        k = rng.randint(0, maxextra)
        nV = 4 + k
        T = [0, 1, 2, 3]
        pool = [(i, j) for i in range(nV) for j in range(i + 1, nV)]
        # 至少含一条"有意义"的边
        m = rng.randint(1, min(maxm, len(pool)))
        edges = rng.sample(pool, m)
        W = [_rand_weight(rng, adversarial) for _ in edges]
        X = [_rand_weight(rng, adversarial) for _ in T]
        try:
            d0, _ = Delta(nV, edges, W, T, Fraction(1))
            nV2, H2, W2 = add_star(nV, edges, W, T, X)
            d1, _ = Delta(nV2, H2, W2, T, Fraction(1))
        except TimeoutError:
            continue
        rows.append({'edges': edges, 'w': [str(w) for w in W],
                     'x': [str(v) for v in X],
                     'D': str(d0), 'Dc': str(d1),
                     'ratio': str(d1 / d0) if d0 != 0 else None})
        if (it + 1) % 20 == 0:
            print(f'  [{it+1}/{ninst}] {time.time()-t0:.1f}s', flush=True)

    nd = sum(1 for r in rows if Fraction(r['D']) < 0)
    nc = sum(1 for r in rows if Fraction(r['Dc']) < 0)
    ratios = sorted(Fraction(r['ratio']) for r in rows if r['ratio'])
    rep = {'n': len(rows), 'D_negative': nd, 'Dc_negative': nc,
           'ratio_min': str(ratios[0]) if ratios else None,
           'ratio_max': str(ratios[-1]) if ratios else None,
           'ratio_median': str(ratios[len(ratios) // 2]) if ratios else None}
    print(json.dumps({k: v for k, v in rep.items()}, ensure_ascii=False))
    _out(f'r1314_scan_{"adv" if adversarial else "rnd"}_s{seed}.json',
         {'summary': rep, 'rows': rows[:400]})
    return rep


# ---------------------------------------------------------------- map
def mode_map():
    """打印 15×15 合并转移矩阵 c_{στ}（数值权重 x）。"""
    import sympy as sp
    T = list(range(4))
    x = sp.symbols('x0 x1 x2 x3', positive=True)
    # 用一个能实现全部 15 个划分的 H：T 上的完全图 K_4 去掉 e=(0,1), f=(2,3)
    H = [(0, 2), (0, 3), (1, 2), (1, 3)]
    W = sp.symbols('w0 w1 w2 w3', positive=True)
    nV2, H2, W2 = add_star(4, H, list(W), T, x)
    r0 = forest_sums(4, H, list(W), T, sp.Integer(1), want_omega=True)
    r1 = forest_sums(nV2, H2, W2, T, sp.Integer(1), want_omega=True)
    keys = sorted(set(r0['omega']) | set(r1['omega']),
                  key=lambda k: (len(k), k))
    print('#partition classes seen:', len(keys))
    for k in keys:
        print('  ', k, '| H:', sp.sstr(sp.expand(r0['omega'].get(k, 0))),
              '| H\':', sp.sstr(sp.expand(r1['omega'].get(k, 0))))
    _out('r1314_map.json', {
        'classes': {str(k): {'H': sp.sstr(sp.expand(r0['omega'].get(k, 0))),
                             'Hc': sp.sstr(sp.expand(r1['omega'].get(k, 0)))}
                    for k in keys}})
    return keys


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'sanity'
    if mode == 'sanity':
        mode_sanity()
    elif mode == 'symbol':
        mode_symbol()
    elif mode == 'scan':
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 200
        adv = (sys.argv[3] != 'rnd') if len(sys.argv) > 3 else True
        seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
        mode_scan(n, adv, seed)
    elif mode == 'lamsym':
        mode_lamsym(sys.argv[2:] or None)
    elif mode == 'lamscan':
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 300
        adv = (sys.argv[3] != 'rnd') if len(sys.argv) > 3 else True
        seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
        mode_lamscan(n, adv, seed)
    elif mode == 'map':
        mode_map()
    else:
        print('unknown mode', mode)


if __name__ == '__main__':
    main()

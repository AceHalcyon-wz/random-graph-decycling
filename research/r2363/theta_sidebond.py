# -*- coding: utf-8 -*-
"""
R2363 跨模型口径转换 · 第一步：在 theta 图上精确重建两个模型

模型 A (arboreal gas / 边集森林 GF):
    Zedge_G(w) = sum_{F subset E, F forest} w^{|F|}
    Port_G     = Zedge_G(w) / (1+w)^{|E|}          [R2362-A]

模型 B (1-定向 site-bond / 顶点集带定向重数 GF, R2348-A):
    Ztilde_G(lam) = sum_{A subset V} lam^{|A|} M(A)
    M(A) = prod_{C in comps(G[A])} |C|   (C 树)
                     * prod 2          (C 单环)
           = 0 if some comp has e(C) > |C|
    校验: Ztilde_{C_n} = tr(T^n), T = R2348-A 四态转移矩阵

独立引擎: 全 2^n / 2^m 子集枚举 + 回滚式并查集 (DSU)，精确整数系数。
用途: 求 theta 图上 Ztilde 的有限闭式，并与 Port 比较。
"""
import json, sys, io
from fractions import Fraction
import sympy as sp

lam, w = sp.symbols('lam w')


# ---------------------------------------------------------------- 图
def cycle_graph(n):
    return [(i, (i + 1) % n) for i in range(n)]


def theta_graph(a, b, c):
    """theta(a,b,c): s=0, t=n-1; 三条 s-t 路径长 a,b,c 条边 (内点不交)。
    总顶点 n=a+b+c-1, 总边 m=a+b+c。"""
    n = a + b + c - 1
    t = n - 1
    edges = []
    nxt = 1
    for L in (a, b, c):
        prev = 0
        for _ in range(L - 1):
            edges.append((prev, nxt))
            prev = nxt
            nxt += 1
        edges.append((prev, t))
    assert nxt == t, (nxt, t)
    assert len(edges) == a + b + c
    return n, edges


# ---------------------------------------------------------------- DSU
class DSU:
    __slots__ = ('p', 'sz', 'ee', 'hist')

    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n
        self.ee = [0] * n
        self.hist = []

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, x, y):
        """加一条边；返回 (根, 是否新合并)。ee[根] 记该分量环超额 +1 计数。"""
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            self.hist.append(('loop', rx))
            self.ee[rx] += 1
            return rx, False
        self.hist.append(('merge', rx, ry))
        if self.sz[rx] < self.sz[ry]:
            rx, ry = ry, rx
        self.p[ry] = rx
        self.sz[rx] += self.sz[ry]
        self.ee[rx] += self.ee[ry]
        return rx, True


def is_forest(n, edges, mask):
    d = DSU(n)
    for i, (u, v) in enumerate(edges):
        if (mask >> i) & 1:
            r, fresh = d.union(u, v)
            if not fresh:
                return False
    return True


# ---------------------------------------------------------------- 模型 A
def Zedge(n, edges, var=w):
    """Zedge_G(w) = sum_F w^{|F|}, F forest。全 2^m 独立枚举。"""
    m = len(edges)
    coeffs = [0] * (n + 1)
    for mask in range(1 << m):
        k = mask.bit_count()
        if k > n - 1:
            continue
        if is_forest(n, edges, mask):
            coeffs[k] += 1
    return sp.Poly(sum(coeffs[k] * var ** k for k in range(n + 1)), var)


def Port_closed(a, b, c, var=w):
    """R2304-A(i) / R2362-A(ii): Port_theta = 1-(xy+xz+yz)+2xyz, r=w/(1+w)"""
    r = var / (1 + var)
    x, y, z = r ** a, r ** b, r ** c
    return sp.cancel(1 - (x * y + x * z + y * z) + 2 * x * y * z)


# ---------------------------------------------------------------- 模型 B
def M_A(n, edges, A_mask, mult_mode='true'):
    """G[A] 的定向重数 M(A)。mult_mode 用于判别性 control 集。"""
    d = DSU(n)
    for (u, v) in edges:
        if (A_mask >> u) & 1 and (A_mask >> v) & 1:
            d.union(u, v)
    roots = {}
    for v in range(n):
        if (A_mask >> v) & 1:
            r = d.find(v)
            if r not in roots:
                roots[r] = [d.sz[r], d.ee[r]]
    out = 1
    for r, (sz, ex) in roots.items():
        # ex = 该分量环超额 (树:0, 单环:1, 更多:>=2)
        if ex >= 2:
            return 0
        if ex == 0:                       # 树分量, 定向数 = |C|
            f = sz if mult_mode != 'tree2' else sz * sz
        else:                             # 单环分量, 定向数 = 2
            f = 2 if mult_mode != 'cyc_size' else (sz if sz > 0 else 2)
        if mult_mode == 'noreweight':
            f = 1
        out *= f
    return out


def Ztilde(n, edges, var=lam, mult_mode='true'):
    """Ztilde_G(lam) = sum_A lam^{|A|} M(A)。全 2^n 独立枚举。"""
    coeffs = [0] * (n + 1)
    for mask in range(1 << n):
        k = mask.bit_count()
        M = M_A(n, edges, mask, mult_mode)
        if M:
            coeffs[k] += M
    return sp.Poly(sum(coeffs[k] * var ** k for k in range(n + 1)), var)


def T_matrix(var=lam):
    """R2348-A 四态转移矩阵。"""
    return sp.Matrix([
        [1, var, 0, 0],
        [1, 0, var, var],
        [1, 0, var, var],
        [1, 0, 0, var],
    ])


def trTn(n, var=lam):
    return sp.expand(sp.trace(T_matrix(var) ** n))


# ---------------------------------------------------------------- 主验证
def run():
    rep = {}

    # --- G1: 模型 B 在圈上对撞 tr(T^n) ---
    g1 = {}
    for n in range(3, 11):
        ez = Ztilde(n, cycle_graph(n)).as_expr()
        tt = trTn(n)
        g1[str(n)] = {'resid': sp.expand(ez - tt) == 0,
                      'Ztilde': str(sp.Poly(ez, lam).as_expr())}
    rep['G1_cycle_collision'] = g1

    # --- G2: 判别性 control 集 (接受 1 正确解, 拒绝 4 故意错解) ---
    n = 6
    E = cycle_graph(n)
    good = Ztilde(n, E).as_expr()
    wrongs = {
        'no_reweight': Ztilde(n, E, mult_mode='noreweight').as_expr(),
        'tree_squared': Ztilde(n, E, mult_mode='tree2').as_expr(),
        'cycle_as_size': Ztilde(n, E, mult_mode='cyc_size').as_expr(),
        'drop_factor2': sp.Poly(good, lam) - sp.Poly(
            sum(c * lam ** k for k, c in enumerate(
                [2 * lam ** n]) ), lam) if False else None,
    }
    # 4th wrong: 把单环重数 2 改成 1 (手工构造)
    coeffs = [int(sp.Poly(good, lam).coeff_monomial(lam ** k)) for k in range(n + 1)]
    coeffs_bad = list(coeffs)
    coeffs_bad[n] -= coeffs[n] // 2          # 圈全顶点项 M=2 -> 1
    wrongs['drop_factor2'] = sum(coeffs_bad[k] * lam ** k for k in range(n + 1))
    ctl = {'accept_correct': sp.expand(good - trTn(n)) == 0}
    for k, v in wrongs.items():
        ctl['reject_' + k] = sp.expand(v - trTn(n)) != 0
    rep['G2_control_set'] = ctl

    # --- G3: 模型 A 在 theta 上对撞 R2304-A(i) 闭式与 Port ---
    g3 = {}
    for (a, b, c) in [(2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3),
                      (1, 2, 2), (1, 1, 2), (2, 3, 4), (3, 4, 5)]:
        n, E = theta_graph(a, b, c)
        m = len(E)
        ze = Zedge(n, E).as_expr()
        U = [sp.expand((1 + w) ** L) for L in (a, b, c)]
        Tt = [w ** L for L in (a, b, c)]
        closed = sp.expand(U[0] * U[1] * U[2]
                           - U[0] * Tt[1] * Tt[2]
                           - U[1] * Tt[0] * Tt[2]
                           - U[2] * Tt[0] * Tt[1]
                           + 2 * Tt[0] * Tt[1] * Tt[2])
        port_enum = sp.cancel(ze / (1 + w) ** m)
        port_closed = Port_closed(a, b, c)
        g3[f'{a},{b},{c}'] = {
            'n': n, 'm': m,
            'Zedge_matches_R2304': sp.expand(ze - closed) == 0,
            'Port_matches_R2362': sp.cancel(port_enum - port_closed) == 0,
            'Zedge': str(sp.Poly(ze, w).as_expr()),
        }
    rep['G3_theta_arboreal'] = g3

    # --- G4: 模型 B 在 theta 上的 Ztilde (新数据) ---
    g4 = {}
    for (a, b, c) in [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2),
                      (2, 2, 3), (2, 3, 3), (3, 3, 3), (1, 2, 3),
                      (2, 3, 4), (3, 4, 5)]:
        n, E = theta_graph(a, b, c)
        zt = Ztilde(n, E).as_expr()
        g4[f'{a},{b},{c}'] = {
            'n': n, 'm': len(E),
            'Ztilde': str(sp.Poly(zt, lam).as_expr()),
            'coeffs': [int(sp.Poly(zt, lam).coeff_monomial(lam ** k))
                       for k in range(n + 1)],
        }
    rep['G4_theta_sitebond'] = g4

    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2363_theta_sidebond.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('G1 all resid zero:', all(v['resid'] for v in rep['G1_cycle_collision'].values()))
    print('G2 control:', rep['G2_control_set'])
    print('G3 Zedge closed:', all(v['Zedge_matches_R2304'] for v in rep['G3_theta_arboreal'].values()))
    print('G3 Port closed:', all(v['Port_matches_R2362'] for v in rep['G3_theta_arboreal'].values()))
    for k, v in rep['G4_theta_sitebond'].items():
        print('G4 theta', k, 'n=', v['n'], 'coeffs=', v['coeffs'])
    print('saved', out)

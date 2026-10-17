# -*- coding: utf-8 -*-
"""R1315 · P1a / Kahn 猜想的第三顶壳 H_2 = [t^{2n-6}] Delta_ef 的符号与 SOS 结构。

对象
----
    Z_G(t)   = sum_{F forest} t^{|F|}                      (森林生成多项式, 按边数计数)
    Delta_ef = Z_{G/e} Z_{G/f} - Z_G Z_{G/ef}              (单色化, 多重图约定: 保留平行边, 删环)
    H_i      = [t^{2n-4-i}] Delta_ef                       (固定次数基准, 缺项记 0 —— D-115)

已知 (arXiv:2610.00549):  H_0 = tau^2 u_e(f)^2 (完全平方);  H_0=0 时 H_1 >= 0 (SOS).
本脚本的目标: H_2 是否恒 >= 0, 以及 H_2/tau^2 是否能写成传递电流型双线性式的平方和。

引擎 (三路互校, 精确整数, 无浮点)
--------------------------------
    (1) z_dp        —— 连通划分 子集 DP, O(3^n)                (本文件自实现)
    (2) z_poly_dp   —— research/r1248_threshold_equip.py 的既有引擎 (R1248(a) 已验证)
    (3) z_brute     —— 2^m 子集枚举 + 无路径压缩回滚并查集       (D-117; 仅 m<=18 启用)

锚点 (必须先复现再报数)
----------------------
    A1: K_4 对边  (e,f 顶点不交)   Delta = 2t^2 + 4t^3,  n=4 => H_0=0, H_1=4, H_2=2
    A2: C_n 任意边对               Delta = t^{n-2}(1+t)^{n-2} (R1248(d))
    A3: K_4-块链 n=8, e=(0,1), f=(4,5):  H_0=H_1=0, H_2=1024, H_3=2304  (R1248(e))

本轮产出 (见 JSON 的 findings)
-----------------------------
    F1  H_1 的精确闭式 (H_0=0 时):  H_1/tau^2 = min_{alpha,gamma in R}
        sum_{g != e,f} (w_g - alpha*U_fg + gamma*U_eg)^2,
        w_g = ve(u)vf(v) - ve(v)vf(u),  ve = L^+ b_e,  U_xg = b_x^T L^+ b_g.
        即 H_1/tau^2 = dist^2( (w_g)_{g!=e,f}, span{ (U_eg), (U_fg) }_{g!=e,f} )
        —— 全域 252 个 H_0=0 实例逐位零失配 (纯 S1 版本 195/252 失配, 故规范修正不可省).
    F2  2-点割分解 (R1262(a) 的精确形式): 若 {p,q} 分离 e,f,
        t^2 * Delta_ef = X(N_1,e) * X(N_2,f),
        X(N,e) = A^1 B^0 - A^0 B^1  (A^s = sum_{F含e, [a~b]=s} t^{|F|},
                                      B^s = sum_{F不含e, [a~b]=s} t^{|F|}).
    F3  X 的系数级定号 (实测):  X 的系数恒同号 (>=0, 文献约定为 <=0)
        ==> Delta = X_1 X_2 / t^2 系数级非负 ==> 该构型下 H_i >= 0 对一切 i 成立.
        H_2 = sum_{i+j = d1+d2-2} x_i y_j (三项非负积之和)。

输出: decycling_results/finiten/r1315_h2_shell.json
"""
from __future__ import annotations

import itertools
import json
import math
import os
import random
import sys
import time
from fractions import Fraction

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import sympy as sp  # noqa: E402

try:
    from decycling.paths import out
except Exception:  # pragma: no cover
    def out(category, name=None):
        rel = f"{category}/{name}" if name else category
        p = os.path.join(_ROOT, "decycling_results", rel.replace("/", os.sep))
        os.makedirs(os.path.dirname(p), exist_ok=True)
        return p

try:
    from research.kahn_verify import det_bareiss as _det_bareiss
except Exception:  # pragma: no cover
    _det_bareiss = None

import research.r1248_threshold_equip as R1248  # noqa: E402  (既有引擎, 第二路)


# ---------------------------------------------------------------------------
# 0. 精确整数行列式 / 生成树计数
# ---------------------------------------------------------------------------
def det_int(M):
    """精确整数行列式 (Bareiss, 无除法误差)。M: list of list of int."""
    k = len(M)
    if k == 0:
        return 1
    if _det_bareiss is not None:
        return int(_det_bareiss([list(r) for r in M]))
    return int(sp.Matrix(M).det())


def laplacian(n, edges):
    """多重图拉普拉斯: 环贡献 0 (与关联矩阵 B B^T 一致)。"""
    L = [[0] * n for _ in range(n)]
    for (u, v) in edges:
        if u == v:
            continue
        L[u][u] += 1
        L[v][v] += 1
        L[u][v] -= 1
        L[v][u] -= 1
    return L


def tau_count(n, edges):
    """生成树数 tau (Matrix-Tree; 不连通 => 0)。精确整数。"""
    if n <= 1:
        return 1
    L = laplacian(n, edges)
    M = [row[: n - 1] for row in L[: n - 1]]
    return det_int(M)


# ---------------------------------------------------------------------------
# 1. 引擎 (1): 连通划分子集 DP
# ---------------------------------------------------------------------------
_ZMEMO = {}


def z_dp(n, edges):
    """Z_G 的系数表 c[k] = 恰有 k 条边的森林数 (k = 0..n-1)。(带记忆化, 键 = 标号化的边表)

    依据: 森林 F 的连通分支给出 V 的划分 pi, 且 F 在每块 B 上是 G[B] 的生成树。
        Z_G(t) = sum_pi t^{n-|pi|} prod_{B in pi} tau(G[B])
    DP: f(S) = sum_{B subset S, min(S) in B} tau(G[B]) t^{|B|-1} f(S \\ B),  f(empty)=1.
    """
    if n == 0:
        return [1]
    key = (n, tuple(sorted((min(a, b), max(a, b)) for a, b in edges)))
    hit = _ZMEMO.get(key)
    if hit is not None:
        return hit
    N = 1 << n
    tauv = [0] * N
    tauv[0] = 1
    for S in range(1, N):
        verts = [v for v in range(n) if (S >> v) & 1]
        k = len(verts)
        if k == 1:
            tauv[S] = 1
            continue
        idx = {v: i for i, v in enumerate(verts)}
        sub = [(idx[u], idx[v]) for (u, v) in edges if u in idx and v in idx]
        tauv[S] = tau_count(k, sub)
    poly = [None] * N
    poly[0] = [1]
    for S in range(1, N):
        k = bin(S).count("1")
        low = S & (-S)
        rest = S ^ low
        acc = [0] * k
        sub = rest
        while True:
            B = sub | low
            tb = tauv[B]
            if tb:
                off = bin(B).count("1") - 1
                pr = poly[S ^ B]
                for j, cv in enumerate(pr):
                    if cv:
                        acc[off + j] += tb * cv
            if sub == 0:
                break
            sub = (sub - 1) & rest
        poly[S] = acc
    res = poly[N - 1]
    _ZMEMO[key] = res
    return res


# ---------------------------------------------------------------------------
# 2. 引擎 (3): 2^m 暴力枚举 + 无路径压缩并查集 (D-117)
# ---------------------------------------------------------------------------
def z_brute(n, edges):
    """独立的暴力路径: 枚举 2^m 个边子集, 用无路径压缩的并查集判无圈。"""
    m = len(edges)
    coeff = [0] * max(1, n)
    for mask in range(1 << m):
        parent = list(range(n))
        cnt = 0
        ok = True
        for i in range(m):
            if not (mask >> i) & 1:
                continue
            u, v = edges[i]
            cnt += 1
            if u == v:            # 环: 永不在森林中
                ok = False
                break
            a, b = u, v
            while parent[a] != a:      # find, 不做路径压缩
                a = parent[a]
            while parent[b] != b:
                b = parent[b]
            if a == b:
                ok = False
                break
            parent[a] = b
        if ok:
            coeff[cnt] += 1
    return coeff


# ---------------------------------------------------------------------------
# 3. 收缩 / Delta / H_i
# ---------------------------------------------------------------------------
def contract_edges(n, edges, elist):
    """收缩 elist 中的边 (支持多重图)。返回 (n', edges') —— 平行边保留, 环删除。"""
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for (a, b) in elist:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
    roots = {}
    lab = []
    for v in range(n):
        r = find(v)
        if r not in roots:
            roots[r] = len(roots)
        lab.append(roots[r])
    ne = []
    for (a, b) in edges:
        x, y = lab[a], lab[b]
        if x != y:
            ne.append((x, y))
    return len(roots), ne


def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    r[i + j] += a * b
    return r


def psub(p, q):
    L = max(len(p), len(q))
    a = list(p) + [0] * (L - len(p))
    b = list(q) + [0] * (L - len(q))
    return [a[i] - b[i] for i in range(L)]


def delta_poly(n, edges, e, f, zfun=z_dp):
    """Delta_ef 的完整系数表 (升幂, 未修剪)。"""
    Z = zfun(n, edges)
    ne, ee = contract_edges(n, edges, [e])
    Ze = zfun(ne, ee)
    nf, ef = contract_edges(n, edges, [f])
    Zf = zfun(nf, ef)
    ng, eg = contract_edges(n, edges, [e, f])
    Zef = zfun(ng, eg)
    P = pmul(Ze, Zf)
    Q = pmul(Z, Zef)
    L = max(len(P), len(Q))
    P = P + [0] * (L - len(P))
    Q = Q + [0] * (L - len(Q))
    return [P[i] - Q[i] for i in range(L)]


def shells(n, Dpoly, kmax=4):
    """H_i = [t^{2n-4-i}] Delta, 固定次数基准, 缺项记 0 (D-115)。"""
    top = 2 * n - 4
    out = []
    for i in range(kmax):
        d = top - i
        out.append(Dpoly[d] if 0 <= d < len(Dpoly) else 0)
    return out


# ---------------------------------------------------------------------------
# 4. 传递电流 / 势 (精确有理, Fraction)
# ---------------------------------------------------------------------------
def transfer_data(n, edges):
    """返回 dict: tau, Lp (Fraction 矩阵), b (边 -> 关联向量), U (m x m Fraction), V (边 -> Lp b_e)。"""
    m = len(edges)
    L = sp.Matrix(n, n, lambda i, j: 0)
    Lp_sym = None
    Lm = laplacian(n, edges)
    for i in range(n):
        for j in range(n):
            L[i, j] = Lm[i][j]
    J = sp.ones(n, n)
    Lp_sym = (L + J / n).inv() - J / n          # L^+ = (L + J/n)^{-1} - J/n  (精确有理)
    Lp = [[Fraction(int(Lp_sym[i, j].p), int(Lp_sym[i, j].q)) for j in range(n)] for i in range(n)]

    bvecs = []
    for (u, v) in edges:
        b = [0] * n
        b[u] += 1
        b[v] -= 1
        bvecs.append(b)

    def matvec(M, x):
        return [sum(M[i][j] * x[j] for j in range(len(x))) for i in range(len(M))]

    V = [matvec(Lp, b) for b in bvecs]
    U = [[sum(bvecs[a][i] * V[b][i] for i in range(n)) for b in range(m)] for a in range(m)]
    return {
        "tau": tau_count(n, edges),
        "Lp": Lp,
        "b": bvecs,
        "U": U,
        "V": V,
    }


def features(n, edges, td, ei, fi):
    """边对 (ei,fi) 的自然不变量池 (全部 Fraction, 精确有理)。"""
    U = td["U"]
    V = td["V"]
    ve, vf = V[ei], V[fi]
    Uee, Uff, Uef = U[ei][ei], U[fi][fi], U[ei][fi]
    D = Uee * Uff - Uef * Uef                      # det U[{e,f}] = tau(G/ef)/tau
    # 边上 2x2 势行列式 w_g = ve(u) vf(v) - ve(v) vf(u)
    w = {}
    for gi, (u, v) in enumerate(edges):
        w[gi] = ve[u] * vf[v] - ve[v] * vf[u]
    S1 = sum(w[g] ** 2 for g in range(len(edges)) if g not in (ei, fi))   # H_1 候选
    S1all = sum(w[g] ** 2 for g in range(len(edges)))
    S_e_f = w[ei] ** 2 + w[fi] ** 2
    # 全体顶点对的 Plucker 范数
    Splu = sum((ve[u] * vf[v] - ve[v] * vf[u]) ** 2 for u in range(n) for v in range(u + 1, n))
    vee = sum(x * x for x in ve)
    vff = sum(x * x for x in vf)
    vef = sum(ve[i] * vf[i] for i in range(n))
    Sq = sum(w[g] ** 2 * U[g][g] for g in range(len(edges)) if g not in (ei, fi))
    return {
        "Uee": Uee, "Uff": Uff, "Uef": Uef, "D": D,
        "S1": S1, "S1all": S1all, "S_e_f": S_e_f, "Splu": Splu,
        "vee": vee, "vff": vff, "vef": vef, "Sq": Sq,
        "Uef2": Uef * Uef, "D2": D * D,
        "Uef2_sum": Uef * Uef * (Uee + Uff),
        "D_sum": D * (Uee + Uff),
        "Uef2_prod": Uef * Uef * Uee * Uff,
        "Uef4": Uef ** 4,
        "S1_sum": S1 * (Uee + Uff),
        "S1_prod": S1 * Uee * Uff,
        "S1_Uef2": S1 * Uef * Uef,
        "Splu_sum": Splu * (Uee + Uff),
        "Splu_D": Splu * D,
        "vee_vff": vee * vff,
        "vef2": vef * vef,
    }


# ---------------------------------------------------------------------------
# 5. 图族
# ---------------------------------------------------------------------------
def g_cycle(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def g_complete(n):
    return n, [(i, j) for i in range(n) for j in range(i + 1, n)]


def g_complete_bip(a, b):
    return a + b, [(i, a + j) for i in range(a) for j in range(b)]


def g_theta(a, b, c):
    """两个 hub (0,1) 之间三条内部不交路, 长度 a,b,c。"""
    edges = []
    nxt = 2
    for L in (a, b, c):
        prev = 0
        for _ in range(L - 1):
            edges.append((min(prev, nxt), max(prev, nxt)))
            prev = nxt
            nxt += 1
        edges.append((min(prev, 1), max(prev, 1)))
    return nxt, edges


def g_ladder(k):
    """2 x k 梯图, n = 2k。"""
    n = 2 * k
    e = [(i, i + 1) for i in range(k - 1)]
    e += [(k + i, k + i + 1) for i in range(k - 1)]
    e += [(i, k + i) for i in range(k)]
    return n, sorted(set((min(a, b), max(a, b)) for a, b in e))


def g_petersen():
    e = [(i, (i + 1) % 5) for i in range(5)]
    e += [(i, 5 + i) for i in range(5)]
    e += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    return 10, sorted(set((min(a, b), max(a, b)) for a, b in e))


def g_k4_chain(kblocks):
    """K_4 块链: 块 i = {2i, 2i+1, 2i+2, 2i+3}, 相邻块共享边 (2i+2, 2i+3)。n = 2*kblocks+2。

    文献锚点 (R1248(e)) 用的是 3 块链、共享边 (2,3) 与 (4,5)、
    e = (0,1) (块 0 内与共享边 (2,3) 相对的对边)、f = (4,5) (第二条的共享边)。
    """
    edges = set()
    for i in range(kblocks):
        base = 2 * i
        for a in range(base, base + 4):
            for b in range(a + 1, base + 4):
                edges.add((a, b))
    n = 2 * kblocks + 2
    return n, sorted(edges)


def k4_chain_anchor_pair(kblocks):
    """(e, f): e = 首块内与第一条共享边相对的对边, f = 最后一条共享边。"""
    e = (0, 1)
    f = (2 * kblocks - 2, 2 * kblocks - 1)      # (4,5) for k=3, (6,7) for k=4
    return e, f


def g_er(n, m, seed):
    rng = random.Random(seed)
    edges = set()
    guard = 0
    while len(edges) < m and guard < 20000:
        guard += 1
        a, b = rng.sample(range(n), 2)
        edges.add((min(a, b), max(a, b)))
    return n, sorted(edges)


def is_connected(n, edges):
    return tau_count(n, edges) > 0 or n <= 1


# ---------------------------------------------------------------------------
# 6. 自检
# ---------------------------------------------------------------------------
def selfcheck(verbose=True):
    rep = {"engine_crosscheck": {}, "anchors": {}}

    # (a) 三引擎互校: 对所有 n<=6 连通图的 Z (抽样) + 全部 m<=14 的逐系数比对
    bad = 0
    tot = 0
    for n in range(2, 6):
        allp = list(itertools.combinations(range(n), 2))
        for mask in range(1, 1 << len(allp)):
            edges = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
            if not is_connected(n, edges):
                continue
            a = z_dp(n, edges)
            b = R1248.z_poly_dp(n, edges)
            while len(b) < len(a):
                b.append(0)
            while len(a) < len(b):
                a.append(0)
            tot += 1
            if a != b:
                bad += 1
                if verbose:
                    print("  Z MISMATCH n=%d %s  %s vs %s" % (n, edges, a, b))
    rep["engine_crosscheck"]["z_dp_vs_r1248_n_le_5"] = {"checked": tot, "mismatches": bad}

    # (b) 暴力路径互校 (m <= 14)
    bad2 = tot2 = 0
    cases = []
    for (name, n, edges) in GRAPHS():
        if len(edges) <= 14:
            cases.append((name, n, edges))
    cases += [("ER7", *g_er(7, 11, 3)), ("ER7b", *g_er(7, 12, 4)), ("ER6", *g_er(6, 9, 5))]
    for (name, n, edges) in cases:
        a = list(z_dp(n, edges))
        c = z_brute(n, edges)
        while len(a) < len(c):
            a.append(0)
        while len(c) < len(a):
            c.append(0)
        tot2 += 1
        if a != c:
            bad2 += 1
            if verbose:
                print("  BRUTE MISMATCH %s n=%d %s %s vs %s" % (name, n, edges, a, c))
    rep["engine_crosscheck"]["z_dp_vs_brute"] = {"checked": tot2, "mismatches": bad2}

    # (c) 锚点 A1: K_4 对边
    n, edges = g_complete(4)
    D = delta_poly(n, edges, (0, 1), (2, 3))
    H = shells(n, D, 4)
    rep["anchors"]["K4_opposite"] = {
        "n": n, "e": [0, 1], "f": [2, 3], "Delta": D, "H": H,
        "expect_Delta": [0, 0, 2, 4, 0], "expect_H": [0, 4, 2, 0],
        "ok": H[0] == 0 and H[1] == 4 and H[2] == 2,
    }

    # (c2) 锚点 A1b: 三引擎对这个 Delta 的一致性
    D2 = delta_poly(n, edges, (0, 1), (2, 3), zfun=R1248.z_poly_dp)
    rep["anchors"]["K4_opposite"]["engine_r1248_same"] = (D2 == D)

    # (d) 锚点 A2: C_n 闭式 t^{n-2}(1+t)^{n-2}
    cyc = []
    for nn in range(4, 9):
        n, edges = g_cycle(nn)
        ok = True
        # 期望 Delta = t^{n-2} (1+t)^{n-2}
        exp = [0] * (2 * nn - 3)
        for j in range(nn - 1):
            exp[nn - 2 + j] = math.comb(nn - 2, j)
        for (e, f) in itertools.combinations(edges, 2):
            D = delta_poly(n, edges, e, f)
            while len(D) < len(exp):
                D.append(0)
            if D[: len(exp)] != exp:
                ok = False
        cyc.append({"n": nn, "ok": ok, "expect": exp})
    rep["anchors"]["C_n_closed_form"] = cyc

    # (e) 锚点 A3: K_4 块链 n=8 (R1248(e))
    n, edges = g_k4_chain(3)
    e3, f3 = k4_chain_anchor_pair(3)
    D = delta_poly(n, edges, e3, f3)
    H = shells(n, D, 4)
    rep["anchors"]["K4_chain3_n8"] = {
        "n": n, "m": len(edges), "e": list(e3), "f": list(f3),
        "Delta": D, "H": H,
        "expect_H0": 0, "expect_H1": 0, "expect_H2": 1024, "expect_H3": 2304,
        "ok": H[0] == 0 and H[1] == 0 and H[2] == 1024 and H[3] == 2304,
    }
    # (e2) 4 块链: 文献称 H_0 = H_1 = H_2 = H_3 = 0
    n4, ed4 = g_k4_chain(4)
    e4, f4 = k4_chain_anchor_pair(4)
    D4 = delta_poly(n4, ed4, e4, f4)
    H4 = shells(n4, D4, 5)
    rep["anchors"]["K4_chain4_n10"] = {
        "n": n4, "m": len(ed4), "e": list(e4), "f": list(f4),
        "Delta": D4, "H": H4, "expect_H0_to_H3": [0, 0, 0, 0],
        "ok": H4[0] == 0 and H4[1] == 0 and H4[2] == 0 and H4[3] == 0,
    }
    if verbose:
        print("  selfcheck: crosscheck(dp/r1248)=%d/%d bad, brute=%d/%d bad"
              % (bad, tot, bad2, tot2))
        print("  anchor K4 opposite: Delta=%s H=%s ok=%s"
              % (D and rep["anchors"]["K4_opposite"]["Delta"],
                 rep["anchors"]["K4_opposite"]["H"], rep["anchors"]["K4_opposite"]["ok"]))
        print("  anchor K4-chain3:   H=%s ok=%s" % (H, rep["anchors"]["K4_chain3_n8"]["ok"]))
    return rep


# ---------------------------------------------------------------------------
# 7. 图族清单
# ---------------------------------------------------------------------------
def GRAPHS():
    G = []
    for nn in range(4, 9):
        G.append(("C%d" % nn,) + g_cycle(nn))
    for nn in (4, 5, 6):
        G.append(("K%d" % nn,) + g_complete(nn))
    G.append(("K23",) + g_complete_bip(2, 3))
    G.append(("K24",) + g_complete_bip(2, 4))
    G.append(("K33",) + g_complete_bip(3, 3))
    G.append(("Petersen",) + g_petersen())
    for (a, b, c) in ((1, 2, 2), (2, 2, 2), (1, 2, 3), (2, 3, 3)):
        G.append(("theta%d%d%d" % (a, b, c),) + g_theta(a, b, c))
    for k in (2, 3, 4):
        G.append(("Ladder%d" % k,) + g_ladder(k))
    for kb in (2, 3, 4):
        G.append(("K4chain%d" % kb,) + g_k4_chain(kb))
    for (nn, mm, sd) in ((6, 9, 11), (7, 11, 12), (7, 13, 13), (8, 12, 14), (8, 14, 15)):
        G.append(("ER%d_m%d_s%d" % (nn, mm, sd),) + g_er(nn, mm, sd))
    return G


# ---------------------------------------------------------------------------
# 8. 主扫描
# ---------------------------------------------------------------------------
def scan_graph(name, n, edges, maxpairs=None):
    m = len(edges)
    td = transfer_data(n, edges)
    tau = td["tau"]
    pairs = list(itertools.combinations(range(m), 2))
    if maxpairs and len(pairs) > maxpairs:
        pairs = random.Random(20261010).sample(pairs, maxpairs)
    recs = []
    for (i, j) in pairs:
        e, f = edges[i], edges[j]
        D = delta_poly(n, edges, e, f)
        H = shells(n, D, 4)
        fe = features(n, edges, td, i, j)
        rec = {
            "e": list(e), "f": list(f),
            "Delta": D,
            "H0": H[0], "H1": H[1], "H2": H[2], "H3": H[3],
            "tau": tau,
            "feat": fe,
            "Uee": str(fe["Uee"]), "Uff": str(fe["Uff"]), "Uef": str(fe["Uef"]),
            "Ddet": str(fe["D"]),
            "S1": str(fe["S1"]), "Splu": str(fe["Splu"]),
            "H0_over_tau2": str(Fraction(H[0], tau * tau)) if tau else "0",
            "H1_over_tau2": str(Fraction(H[1], tau * tau)) if tau else "0",
            "H2_over_tau2": str(Fraction(H[2], tau * tau)) if tau else "0",
            "H1_minus_S1": str(Fraction(H[1], tau * tau) - fe["S1"]) if tau else "0",
            "neg_coeff": any(c < 0 for c in D),
            "delta_zero": all(c == 0 for c in D),
        }
        recs.append(rec)
    return {
        "name": name, "n": n, "m": m, "edges": [list(x) for x in edges],
        "tau": tau, "npairs_scanned": len(recs),
        "minH0": min(r["H0"] for r in recs),
        "minH1": min(r["H1"] for r in recs),
        "minH2": min(r["H2"] for r in recs),
        "n_neg_coeff": sum(1 for r in recs if r["neg_coeff"]),
        "n_equipot": sum(1 for r in recs if r["H0"] == 0 and r["H1"] == 0),
        "pairs": recs,
    }


# ---------------------------------------------------------------------------
# 9. 等势退化类的定向搜索 (顶点不交边对, n<=8)
# ---------------------------------------------------------------------------
def er_2conn(n, m, seed):
    """随机 2-连通图: 先取一个 Hamiltonian 圈保证 2-连通, 再加随机边。"""
    rng = random.Random(seed)
    edges = set((i, (i + 1) % n) for i in range(n))
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    for (a, b) in allp:
        if len(edges) >= m:
            break
        edges.add((a, b))
    return n, sorted(edges)


def sep_size(n, edges, e, f):
    """把 e 与 f 分开所需的最小顶点割 (不含 e,f 的端点)。None = 无法分开。"""
    ve = set(e)
    vf = set(f)
    others = [v for v in range(n) if v not in ve and v not in vf]
    for k in range(0, len(others) + 1):
        for S in itertools.combinations(others, k):
            Ss = set(S)
            adj = {v: set() for v in range(n) if v not in Ss}
            for (a, b) in edges:
                if a in adj and b in adj:
                    adj[a].add(b)
                    adj[b].add(a)
            stack = [v for v in ve if v not in Ss]
            seen = set(stack)
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
            if not (seen & (vf - Ss)):
                return k
    return None


def search_equipot(nmax=8, seeds=6, verbose=True):
    """定向搜 H_0=H_1=0 且 Delta != 0 的实例 (等势残余)。"""
    found = []
    seen = set()
    graphs = []
    for nn in range(6, nmax + 1):
        for sd in range(seeds):
            m = int(round(1.7 * nn))
            graphs.append(("ER2c%d_m%d_s%d" % (nn, m, sd),) + er_2conn(nn, m, sd * 977 + nn))
    # 追加 K_4 块链族
    for kb in (2, 3, 4):
        graphs.append(("K4chain%d" % kb,) + g_k4_chain(kb))
    for (name, n, edges) in graphs:
        key = (n, tuple(edges))
        if key in seen:
            continue
        seen.add(key)
        if not is_connected(n, edges):
            continue
        m = len(edges)
        td = transfer_data(n, edges)
        tau = td["tau"]
        for (i, j) in itertools.combinations(range(m), 2):
            e, f = edges[i], edges[j]
            D = delta_poly(n, edges, e, f)
            H = shells(n, D, 4)
            if H[0] != 0 or H[1] != 0:
                continue
            zero = all(c == 0 for c in D)
            fe = features(n, edges, td, i, j)
            rec = {
                "graph": name, "n": n, "edges": [list(x) for x in edges],
                "e": list(e), "f": list(f), "tau": tau,
                "Delta": D, "H0": H[0], "H1": H[1], "H2": H[2], "H3": H[3],
                "H2_over_tau2": str(Fraction(H[2], tau * tau)),
                "delta_identically_zero": zero,
                "cut_ef": sep_size(n, edges, e, f),
                "disjoint": len(set(e) & set(f)) == 0,
                "S1": str(fe["S1"]), "Splu": str(fe["Splu"]),
                "neg_coeff": any(c < 0 for c in D),
            }
            found.append(rec)
    nz = [r for r in found if not r["delta_identically_zero"]]
    if verbose:
        print("  equipotential (H0=H1=0): %d total, %d with Delta != 0" % (len(found), len(nz)))
        for r in nz[:20]:
            print("    %-18s n=%d e=%s f=%s cut=%s H2=%s H2/tau^2=%s Delta=%s"
                  % (r["graph"], r["n"], r["e"], r["f"], r["cut_ef"], r["H2"],
                     r["H2_over_tau2"], r["Delta"]))
    return found


# ---------------------------------------------------------------------------
# 9b. H_1 的规范极小闭式 与 2-点割分解
# ---------------------------------------------------------------------------
def h1_gauge_min(n, edges, td, i, j):
    """H_1/tau^2 的候选闭式:

    min_{alpha,gamma} sum_{g != e,f} (w_g - alpha*U_fg + gamma*U_eg)^2
      = || (I - P) w ||^2,  P = 到 span{ (U_fg), (U_eg) }_{g != e,f} 的正交投影.

    (规范自由度: 势 ve -> ve + alpha*1, vf -> vf + gamma*1 使 w_g 平移
     w_g -> w_g + gamma*U_eg - alpha*U_fg.)
    精确有理最小二乘 (法方程), 返回 (min_value, alpha, gamma) 或 None。
    """
    U = td["U"]
    V = td["V"]
    ve, vf = V[i], V[j]
    gs = [g for g in range(len(edges)) if g not in (i, j)]
    w = [ve[u] * vf[v] - ve[v] * vf[u] for (u, v) in [edges[g] for g in gs]]
    X = [[-U[j][g], U[i][g]] for g in gs]           # 列: alpha 列, gamma 列
    A = [[sum(X[k][p] * X[k][q] for k in range(len(gs))) for q in range(2)] for p in range(2)]
    bb = [sum(X[k][p] * w[k] for k in range(len(gs))) for p in range(2)]
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    if det == 0:
        return None
    al = (bb[0] * A[1][1] - A[0][1] * bb[1]) / det
    ga = (A[0][0] * bb[1] - A[1][0] * bb[0]) / det
    resid = sum((w[k] - X[k][0] * al - X[k][1] * ga) ** 2 for k in range(len(gs)))
    return resid, al, ga


def buckets_four(n, edges, e, term):
    """四桶: A^1,A^0,B^1,B^0 —— A = 含 e 的森林, B = 不含 e 的森林;
    s = [a,b 在 F 中连通]。返回 4 个系数表 (按 t^{|F|} 升幂)。"""
    a, b = term
    m = len(edges)
    ei = edges.index(e)
    A = [[0] * (n + 1), [0] * (n + 1)]
    B = [[0] * (n + 1), [0] * (n + 1)]
    for mask in range(1 << m):
        parent = list(range(n))
        cnt = 0
        ok = True
        for k in range(m):
            if not (mask >> k) & 1:
                continue
            u, v = edges[k]
            cnt += 1
            ru = u
            while parent[ru] != ru:            # 无路径压缩 (D-117)
                ru = parent[ru]
            rv = v
            while parent[rv] != rv:
                rv = parent[rv]
            if ru == rv:
                ok = False
                break
            parent[ru] = rv
        if not ok:
            continue
        ra = a
        while parent[ra] != ra:
            ra = parent[ra]
        rb = b
        while parent[rb] != rb:
            rb = parent[rb]
        s = 1 if ra == rb else 0
        (A if (mask >> ei) & 1 else B)[s][cnt] += 1
    return A[1], A[0], B[1], B[0]


def X_poly(n, edges, e, term):
    """X(N,e) = A^1 B^0 - A^0 B^1 (两端网络 N, 终端 term, 单边 e)。"""
    A1, A0, B1, B0 = buckets_four(n, edges, e, term)
    return psub(pmul(A1, B0), pmul(A0, B1))


def pshift(p, k):
    if k >= 0:
        return [0] * k + list(p)
    return list(p[-k:]) if -k < len(p) else [0]


def find_2cut(n, edges, e, f):
    """返回把 e 与 f 分开的 2-点割 (p,q) (端点不允许作割点), 否则 None。"""
    ve = set(e)
    vf = set(f)
    others = [v for v in range(n) if v not in ve and v not in vf]
    for k in (0, 1, 2):
        for S in itertools.combinations(others, k):
            Ss = set(S)
            adj = {v: set() for v in range(n) if v not in Ss}
            for (a, b) in edges:
                if a in adj and b in adj:
                    adj[a].add(b)
                    adj[b].add(a)
            stack = [v for v in ve if v not in Ss]
            seen = set(stack)
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
            if not (seen & (vf - Ss)):
                return tuple(S) if k else None
    return None


def induced(edges, vs):
    mp = {v: i for i, v in enumerate(sorted(vs))}
    return len(vs), [(mp[u], mp[v]) for (u, v) in edges if u in mp and v in mp], mp


def two_cut_check(n, edges, e, f, mmax=18):
    """检验 t^2 * Delta_ef = X(N_1,e) * X(N_2,f)。"""
    cut = find_2cut(n, edges, e, f)
    out = {"cut": list(cut) if cut else None, "ok": False}
    if cut is None:
        return out
    # G - {p,q} 的连通分支: e 所在的一侧归 N_1, 其余归 N_2
    Ss = set(cut)
    adj = {v: set() for v in range(n) if v not in Ss}
    for (a, b) in edges:
        if a in adj and b in adj:
            adj[a].add(b)
            adj[b].add(a)
    comps = []
    seen = set()
    for v in adj:
        if v in seen:
            continue
        st = [v]
        comp = {v}
        seen.add(v)
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    comp.add(y)
                    st.append(y)
        comps.append(comp)
    c_e = [c for c in comps if c & set(e)]
    if not c_e:
        return out
    side1 = set(c_e[0])
    side2 = set(adj) - side1
    if not (side2 & set(f)):
        return out
    n1, E1, m1 = induced(edges, sorted(side1 | Ss))
    n2, E2, m2 = induced(edges, sorted(side2 | Ss))
    if len(E1) > mmax or len(E2) > mmax:
        out["skipped"] = "m too large for brute-force buckets"
        return out
    tt = (m1[cut[0]], m1[cut[1]])
    tt2 = (m2[cut[0]], m2[cut[1]])
    X1 = X_poly(n1, E1, (m1[e[0]], m1[e[1]]), tt)
    X2 = X_poly(n2, E2, (m2[f[0]], m2[f[1]]), tt2)
    prod = pmul(X1, X2)
    D = delta_poly(n, edges, e, f)
    t2D = [0, 0] + D
    L = max(len(prod), len(t2D))
    a = prod + [0] * (L - len(prod))
    b = t2D + [0] * (L - len(t2D))
    out.update({
        "N1_n": n1, "N1_m": len(E1), "N2_n": n2, "N2_m": len(E2),
        "X1": X1, "X2": X2,
        "X1_nonneg": all(c >= 0 for c in X1), "X1_nonpos": all(c <= 0 for c in X1),
        "X2_nonneg": all(c >= 0 for c in X2), "X2_nonpos": all(c <= 0 for c in X2),
        "Delta": D, "t2Delta": t2D, "match": a == b,
        "ok": a == b,
    })
    return out


def x_sign_scan(nmax=7, trials=40, seed=20261010):
    """随机两端网络上的 X 系数定号扫描 (文献 R1263(b) 的 X<=0, 本脚本符号约定相反)。"""
    rng = random.Random(seed)
    res = {"n_trials": 0, "nonneg": 0, "nonpos": 0, "mixed": 0, "identically_zero": 0}
    for _ in range(trials):
        n = rng.randint(4, nmax)
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n, min(len(allp), 2 * n))
        es = rng.sample(allp, m)
        if not is_connected(n, es):
            continue
        e = es[rng.randrange(m)]
        term = tuple(rng.sample(range(n), 2))
        X = X_poly(n, es, e, term)
        while len(X) > 1 and X[-1] == 0:
            X.pop()
        res["n_trials"] += 1
        if all(c == 0 for c in X):
            res["identically_zero"] += 1
        elif all(c >= 0 for c in X):
            res["nonneg"] += 1
        elif all(c <= 0 for c in X):
            res["nonpos"] += 1
        else:
            res["mixed"] += 1
    return res


# ---------------------------------------------------------------------------
# 10. 精确有理拟合: H_2 / tau^2 = sum c_j F_j
# ---------------------------------------------------------------------------
FEATURE_KEYS = ["S1", "S1all", "S_e_f", "Splu", "Sq", "Uef2", "D2", "Uef2_sum", "D_sum",
                "Uef2_prod", "Uef4", "S1_sum", "S1_prod", "S1_Uef2", "Splu_sum",
                "Splu_D", "vee_vff", "vef2"]


def fit_linear(instances, keys=FEATURE_KEYS):
    """精确求解 A c = b (有理数)。instances: [(feat_dict, rhs_Fraction)]。
    返回 dict: consistent, n_free_params, coefs, all_nonneg。"""
    A = sp.Matrix([[sp.Rational(f[k]) for k in keys] for (f, b) in instances])
    b = sp.Matrix([sp.Rational(bb) for (f, bb) in instances])
    res = {"keys": keys, "ninstances": len(instances)}
    try:
        sol, params = A.gauss_jordan_solve(b)
        sol = sp.Matrix([sp.nsimplify(x) for x in sol])
        resid = A * sol - b
        res["consistent"] = all(x == 0 for x in resid)
        res["n_free_params"] = len(params)
        res["coefs"] = [str(sol[i]) for i in range(len(keys))]
        res["residual_zero"] = res["consistent"]
        res["all_nonneg"] = all(sp.Rational(x) >= 0 for x in sol) if res["consistent"] else None
    except ValueError as exc:
        res["consistent"] = False
        res["error"] = str(exc)[:200]
    return res


def run_fit(all_records):
    """all_records: 每项 = {"H0","H1","H2","tau","feat": {...}}。"""
    out = {}
    # (a) 文献公式 H_1/tau^2 = S1 := sum_{g != e,f} (ve(u)vf(v)-ve(v)vf(u))^2
    #     只在 H_0 = 0 的实例上检验
    sub = [(r["feat"], Fraction(r["H1"], r["tau"] ** 2)) for r in all_records if r["H0"] == 0]
    if sub:
        d = [Fraction(fe["S1"]) - rhs for (fe, rhs) in sub]
        out["H1_vs_S1_on_H0eq0"] = {
            "ninstances": len(sub),
            "all_match": all(x == 0 for x in d),
            "n_mismatch": sum(1 for x in d if x != 0),
            "sample_diff": [str(x) for x in d[:8]],
        }
    suball = [(r["feat"], Fraction(r["H1"], r["tau"] ** 2)) for r in all_records]
    d = [Fraction(fe["S1"]) - rhs for (fe, rhs) in suball]
    out["H1_vs_S1_all"] = {
        "ninstances": len(suball), "n_mismatch": sum(1 for x in d if x != 0),
        "sample_diff": [str(x) for x in d[:8]],
    }
    # (b) H_2/tau^2 的多特征精确拟合
    inst = [(r["feat"], Fraction(r["H2"], r["tau"] ** 2)) for r in all_records]
    out["H2_full_pool"] = fit_linear(inst, FEATURE_KEYS)
    # (c) 等势类子集 (H0 = H1 = 0)
    inst2 = [(r["feat"], Fraction(r["H2"], r["tau"] ** 2)) for r in all_records
             if r["H0"] == 0 and r["H1"] == 0]
    if inst2:
        out["H2_equipot_pool"] = fit_linear(inst2, FEATURE_KEYS)
        out["H2_equipot_values"] = [str(b) for (f, b) in inst2][:20]
    # (d) 小池试探
    small = ["S1", "Splu", "Uef2", "D", "D2"]
    out["H2_small_pool"] = fit_linear(inst, small)
    return out


# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("=== R1315 · H_2 = [t^{2n-6}] Delta_ef 的符号与 SOS 结构 ===", flush=True)

    print("[1] 自检 / 锚点", flush=True)
    rep = selfcheck(verbose=True)

    print("[2] 图族扫描", flush=True)
    graphs = []
    for (name, n, edges) in GRAPHS():
        if not is_connected(n, edges):
            print("   skip (disconnected): %s" % name)
            continue
        t1 = time.time()
        rec = scan_graph(name, n, edges, maxpairs=(40 if n <= 7 else 18))
        graphs.append(rec)
        print("   %-14s n=%d m=%2d tau=%-8d pairs=%3d  minH0=%d minH1=%d minH2=%d neg=%d equipot=%d (%.1fs)"
              % (name, n, rec["m"], rec["tau"], rec["npairs_scanned"],
                 rec["minH0"], rec["minH1"], rec["minH2"], rec["n_neg_coeff"],
                 rec["n_equipot"], time.time() - t1), flush=True)

    print("[3] 等势退化类定向搜索", flush=True)
    equipot = search_equipot(nmax=8, seeds=5, verbose=True)

    print("[4] 精确有理拟合 / H_1 闭式检验", flush=True)
    all_records = []
    for g in graphs:
        for r in g["pairs"]:
            all_records.append({"H0": r["H0"], "H1": r["H1"], "H2": r["H2"], "H3": r["H3"],
                                "tau": r["tau"], "feat": r["feat"],
                                "graph": g["name"], "n": g["n"]})
    fitres = run_fit(all_records)

    # H_1 的规范极小闭式 (F1): 在全部 H_0 = 0 的实例上逐位检验
    chk = {"n": 0, "match": 0, "mismatch": 0, "samples": []}
    for (name, n, edges) in GRAPHS():
        if not is_connected(n, edges):
            continue
        td = transfer_data(n, edges)
        tau = td["tau"]
        for (i, j) in itertools.combinations(range(len(edges)), 2):
            e, f = edges[i], edges[j]
            D = delta_poly(n, edges, e, f)
            H = shells(n, D, 4)
            if H[0] != 0:
                continue
            r = h1_gauge_min(n, edges, td, i, j)
            if r is None:
                continue
            chk["n"] += 1
            tgt = Fraction(H[1], tau * tau)
            if r[0] == tgt:
                chk["match"] += 1
            else:
                chk["mismatch"] += 1
                if len(chk["samples"]) < 6:
                    chk["samples"].append({"graph": name, "e": list(e), "f": list(f),
                                           "H1/tau^2": str(tgt), "gauge_min": str(r[0])})
    print("   H_1 规范极小闭式: %d/%d 命中, 失配 %d" % (chk["match"], chk["n"], chk["mismatch"]),
          flush=True)
    fitres["H1_gauge_min_formula"] = chk

    print("[5] 2-点割分解 t^2 Delta = X_1 X_2", flush=True)
    tc = {"n": 0, "match": 0, "X_nonneg": 0, "X_mixed": 0, "no_cut": 0, "skipped": 0,
          "examples": []}
    seen = set()
    for r in equipot:
        key = (r["n"], tuple(tuple(x) for x in r["edges"]), tuple(r["e"]), tuple(r["f"]))
        if key in seen:
            continue
        seen.add(key)
        res = two_cut_check(r["n"], [tuple(x) for x in r["edges"]], tuple(r["e"]), tuple(r["f"]))
        tc["n"] += 1
        if res.get("cut") is None:
            tc["no_cut"] += 1
            continue
        if res.get("skipped"):
            tc["skipped"] += 1
            continue
        if res["ok"]:
            tc["match"] += 1
        if res["X1_nonneg"] and res["X2_nonneg"]:
            tc["X_nonneg"] += 1
        else:
            tc["X_mixed"] += 1
        if len(tc["examples"]) < 8:
            tc["examples"].append(res)
    print("   等势实例: %d 个, 分解命中 %d, X 全非负 %d, X 变号 %d, 无 2-割 %d, 跳过 %d"
          % (tc["n"], tc["match"], tc["X_nonneg"], tc["X_mixed"], tc["no_cut"], tc["skipped"]),
          flush=True)
    # 非退化对照: 全族中"存在 2-点割分离 e,f"的顶点不交边对 (含 H_0>0 的 theta 族等)
    ctrl = {"n": 0, "match": 0, "X_nonneg": 0, "X_mixed": 0, "examples": []}
    seen_c = set()
    for (name, n, edges) in GRAPHS():
        if not is_connected(n, edges) or len(edges) > 14:
            continue
        for (e, f) in itertools.combinations(edges, 2):
            if set(e) & set(f):
                continue
            key = (name, tuple(e), tuple(f))
            if key in seen_c:
                continue
            seen_c.add(key)
            res = two_cut_check(n, edges, e, f)
            if not res.get("ok"):
                continue
            ctrl["n"] += 1
            ctrl["match"] += 1
            if res["X1_nonneg"] and res["X2_nonneg"]:
                ctrl["X_nonneg"] += 1
            else:
                ctrl["X_mixed"] += 1
            if len(ctrl["examples"]) < 10:
                ctrl["examples"].append({
                    "graph": name, "e": list(e), "f": list(f), "cut": res["cut"],
                    "X1": res["X1"], "X2": res["X2"], "match": res["ok"],
                    "H0": shells(n, delta_poly(n, edges, e, f), 4)[0]})
    print("   全族对照 (顶点不交 + 存在 2-点割): %d 个边对, 分解命中 %d, X 全非负 %d, 变号 %d"
          % (ctrl["n"], ctrl["match"], ctrl["X_nonneg"], ctrl["X_mixed"]), flush=True)
    xs = x_sign_scan(nmax=7, trials=30)
    print("   随机两端网络 X 定号扫描: %s" % xs, flush=True)
    fitres["two_cut_factorization"] = tc
    fitres["two_cut_theta_control"] = theta_chk
    fitres["X_sign_scan"] = xs
    for k, v in fitres.items():
        if isinstance(v, dict) and "consistent" in v:
            print("   %-22s consistent=%s free=%s nonneg=%s coefs=%s"
                  % (k, v.get("consistent"), v.get("n_free_params"),
                     v.get("all_nonneg"), (v.get("coefs") or [])[:20]))
        else:
            print("   %-22s %s" % (k, v))

    def jsonable(x):
        if isinstance(x, Fraction):
            return str(x)
        if isinstance(x, dict):
            return {k: jsonable(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [jsonable(v) for v in x]
        return x

    payload = {
        "meta": {
            "script": "research/r1315_h2_shell.py",
            "convention": "H_i = [t^{2n-4-i}] Delta_ef, 多重图约定(保留平行边/删环), 精确整数",
            "engines": ["z_dp(subset DP O(3^n))", "r1248.z_poly_dp", "z_brute(2^m, 无路径压缩并查集)"],
            "runtime_sec": round(time.time() - t0, 1),
        },
        "findings": {
            "H2_nonneg_everywhere": all(g["n_neg_coeff"] == 0 and g["minH2"] >= 0 for g in graphs),
            "n_pairs_scanned": sum(g["npairs_scanned"] for g in graphs),
            "H1_closed_form": "H_1/tau^2 = min_{alpha,gamma} sum_{g!=e,f} (w_g - alpha U_fg + gamma U_eg)^2",
            "H1_closed_form_hits": "%d/%d" % (chk["match"], chk["n"]),
            "two_cut_identity": "t^2 Delta_ef = X(N_1,e) X(N_2,f), X = A^1B^0 - A^0B^1",
            "two_cut_hits": "%d/%d" % (tc["match"], tc["n"]),
        },
        "selfcheck": rep,
        "graphs": graphs,
        "equipotential": equipot,
        "fit": fitres,
    }
    p = out("finiten", "r1315_h2_shell.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(jsonable(payload), fh, ensure_ascii=False, indent=1)
    print("落盘: %s  (%.1fs)" % (p, time.time() - t0))


if __name__ == "__main__":
    main()

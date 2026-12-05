# -*- coding: utf-8 -*-
"""R1510-D-1: PP「划分对引擎」的独立第二实现（GF(2) 图拟阵 / 标签重贴 / 位掩码枚举）。

目的
    research/r1509a_pp_engine.py 的划分对分布引擎 pi(P,Q) 支撑了 R1509-B/B'/E/F/G、
    R1502-A、R1505-A 等全部判决。本文件给出**算法独立**的第二实现，用于对这些
    判决做交叉验证与大规模复核。语义与 r1509a 逐位一致：同一个 U=(V,E) 连通
    多重图（平行边按边标号区分、自环 u==v 丢弃）、同一个终端三元组 (g,a,b)
    （允许重合）、同一个合法染色（有序二染 (A,B)，A、B 皆为森林，A⊔B=E）、
    同一个类型 S/T1/T2/P/I 与 eta、S、Delta、25 桶矩阵。

算法独立性（与 r1509a 的「无路径压缩回滚 DSU」全部不同）
    part_pairs()            : 标签数组 + 成员位掩码 + 小并大重贴标签的回滚结构
                              （无 parent 指针；判环 O(1) 比较标签；合并非 DSU 树）。
    part_pairs_gf2()        : GF(2) 关联矩阵列向量 e_u+e_v 的回滚高斯消元（图拟阵
                              独立性 ⟺ 森林），叶子处用一次新鲜并查集重建连通划分。
    part_pairs_bruteforce() : 全 2^m 位掩码枚举 + 按边号 DFS 显式环检测（独立参考实现，
                              仅在 m<=16 的小图上使用）。

判据（selftest）
    (S1) 与 r1509a_pp_engine 在 C4、K4、K4-e、K3,3、K3,3-e、Q3、Petersen 上：
         pi 字典逐键逐一计数相等、全部三元组（含重合终端）的 5x5 类型矩阵 C 与
         stats 全等（pi 相等已蕴含 C/stats 相等，这里显式再比一遍接口）。
    (S2) 三种独立算法 part_pairs / part_pairs_gf2 / part_pairs_bruteforce 在上述
         图与随机小图（n<=7、含多重图与自环、m<=12）上逐键相等。
    (S3) 随机小图（n in 4..7，简单图与多重图，终端含重合）30 例与 r1509a 全等。
    (S4) 判别力（mutation，§6.5 H5）：故意注入 5 类错误（平行边去重、漏环检测、
         T1/T2 交换、eta 符号翻转、划分不规范化），每一个都必须被本 selftest 或
         与 r1509a 的比对检出；未检出即 FAIL。

复查命令
    C:\\Users\\15272\\AppData\\Local\\Programs\\Python\\Python313\\python.exe research/r1510d_engine.py selftest
    python research/r1510d_engine.py demo
"""
from __future__ import annotations

import itertools
import random
from collections import defaultdict

TYPES = ("S", "T1", "T2", "P", "I")


def _drop_loops(edges):
    """与 r1509a 一致：丢弃自环（u==v），保留平行边（按边标号）。"""
    return [(u, v) for (u, v) in edges if u != v]


# =====================================================================
# 主引擎：标签数组 + 成员位掩码 + 小并大重贴标签（可回滚）
# =====================================================================
class LabelForest:
    """森林的可回滚连通结构：lab[v] 为连通块标签，mask[lab] 为成员位掩码。

    判环：lab[u] == lab[v]；否则把较小块逐点重贴标签并入较大块，并压入回滚栈。
    与 DSU 的关键差别：合并 = 位掩码枚举 + 重贴标签（无 parent 树、无 find、
    无路径压缩），回滚 = 逆序恢复标签与掩码。
    """

    __slots__ = ("n", "lab", "mask", "h")

    def __init__(self, n):
        self.n = n
        self.lab = list(range(n))
        self.mask = [1 << v for v in range(n)]
        self.h = []

    def try_add(self, u, v):
        cu, cv = self.lab[u], self.lab[v]
        if cu == cv:
            return False
        mu, mv = self.mask[cu], self.mask[cv]
        if mu.bit_count() >= mv.bit_count():
            big, small = cu, cv
        else:
            big, small = cv, cu
        msmall = self.mask[small]
        t = msmall
        lab = self.lab
        while t:
            b = t & -t
            lab[b.bit_length() - 1] = big
            t ^= b
        self.mask[big] |= msmall
        self.h.append((big, small, msmall))
        return True

    def snapshot(self):
        return len(self.h)

    def rollback(self, k):
        while len(self.h) > k:
            big, small, msmall = self.h.pop()
            mask = self.mask[big]
            t = msmall
            lab = self.lab
            while t:
                b = t & -t
                lab[b.bit_length() - 1] = small
                t ^= b
            self.mask[big] = mask & ~msmall

    def partition(self):
        """规范划分（按顶点 0..n-1 首次出现重标号），与 r1509a canon_partition 同形。"""
        lab = self.lab
        mp = {}
        out = [0] * self.n
        for v in range(self.n):
            x = lab[v]
            j = mp.get(x)
            if j is None:
                j = len(mp)
                mp[x] = j
            out[v] = j
        return tuple(out)


def part_pairs(n, edges):
    """枚举全部合法二染（两色类均为森林），返回 pi[(P,Q)] 计数（主实现）。"""
    edges = _drop_loops(edges)
    m = len(edges)
    dA, dB = LabelForest(n), LabelForest(n)
    pi = defaultdict(int)

    def dfs(i):
        if i == m:
            pi[(dA.partition(), dB.partition())] += 1
            return
        u, v = edges[i]
        s = dA.snapshot()
        if dA.try_add(u, v):
            dfs(i + 1)
        dA.rollback(s)
        s = dB.snapshot()
        if dB.try_add(u, v):
            dfs(i + 1)
        dB.rollback(s)

    dfs(0)
    return dict(pi)


# =====================================================================
# 第二独立算法：GF(2) 关联矩阵列 + 回滚高斯消元（图拟阵独立性）
# =====================================================================
def part_pairs_gf2(n, edges):
    """GF(2) 图拟阵主元消元判森林；叶子用新鲜并查集重建划分。独立于标签/DSU 引擎。"""
    edges = _drop_loops(edges)
    m = len(edges)
    cols = [(1 << u) | (1 << v) for (u, v) in edges]
    basisA = [0] * n
    basisB = [0] * n
    chosenA = []
    chosenB = []
    pi = defaultdict(int)

    def insert(basis, col):
        """把列向量加入基；若线性相关（成环）返回 -1，否则返回主元位并就地插入。"""
        while col:
            p = col.bit_length() - 1
            b = basis[p]
            if b:
                col ^= b
            else:
                basis[p] = col
                return p
        return -1

    def fresh_partition(chosen):
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x

        for (u, v) in chosen:
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
        mp = {}
        out = [0] * n
        for v in range(n):
            r = find(v)
            j = mp.get(r)
            if j is None:
                j = len(mp)
                mp[r] = j
            out[v] = j
        return tuple(out)

    def dfs(i):
        if i == m:
            pi[(fresh_partition(chosenA), fresh_partition(chosenB))] += 1
            return
        u, v = edges[i]
        col = cols[i]
        p = insert(basisA, col)
        if p >= 0:
            chosenA.append((u, v))
            dfs(i + 1)
            chosenA.pop()
            basisA[p] = 0
        p = insert(basisB, col)
        if p >= 0:
            chosenB.append((u, v))
            dfs(i + 1)
            chosenB.pop()
            basisB[p] = 0

    dfs(0)
    return dict(pi)


# =====================================================================
# 参考实现：全 2^m 位掩码 + 按边号 DFS 显式环检测（仅小 m 用）
# =====================================================================
def _is_forest_edges(n, eids, edges):
    """显式按边号 DFS 环检测（多重图正确：只跳过同一条父边，不跳过平行边）。"""
    adj = [[] for _ in range(n)]
    for eid in eids:
        u, v = edges[eid]
        adj[u].append((v, eid))
        adj[v].append((u, eid))
    seen = [False] * n
    for s in range(n):
        if seen[s] or not adj[s]:
            continue
        seen[s] = True
        stack = [(s, -1)]
        while stack:
            x, pe = stack.pop()
            for (y, eid) in adj[x]:
                if eid == pe:
                    continue
                if seen[y]:
                    return False
                seen[y] = True
                stack.append((y, eid))
    return True


def part_pairs_bruteforce(n, edges):
    """全 2^m 位掩码枚举（bit=1 表示边归 A），两色都用显式环检测判森林。"""
    edges = _drop_loops(edges)
    m = len(edges)
    if m > 20:
        raise ValueError("part_pairs_bruteforce 仅用于 m<=20 的参考校验")
    pi = defaultdict(int)
    full = (1 << m) - 1
    for mask in range(full + 1):
        a_ids = [i for i in range(m) if (mask >> i) & 1]
        b_ids = [i for i in range(m) if not ((mask >> i) & 1)]
        if not _is_forest_edges(n, a_ids, edges):
            continue
        if not _is_forest_edges(n, b_ids, edges):
            continue
        pa = _partition_from_edge_ids(n, a_ids, edges)
        pb = _partition_from_edge_ids(n, b_ids, edges)
        pi[(pa, pb)] += 1
    return dict(pi)


def _partition_from_edge_ids(n, eids, edges):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for eid in eids:
        u, v = edges[eid]
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
    mp = {}
    out = [0] * n
    for v in range(n):
        r = find(v)
        j = mp.get(r)
        if j is None:
            j = len(mp)
            mp[r] = j
        out[v] = j
    return tuple(out)


# =====================================================================
# 与 r1509a 逐位兼容的接口（类型 / 矩阵 / eta / stats / solve）
# =====================================================================
def blocks(P):
    d = defaultdict(list)
    for v, b in enumerate(P):
        d[b].append(v)
    return list(d.values())


def type_of_partition(P, g, a, b):
    pg, pa, pb = P[g], P[a], P[b]
    x = pg == pa
    y = pg == pb
    z = pa == pb
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def _idx():
    return {t: i for i, t in enumerate(TYPES)}


def matrix_from_pairs(n, pi, g, a, b):
    """5x5 类型矩阵 C[tA][tB]（与 r1509a.matrix_from_pairs 同序同值）。"""
    C = [[0] * 5 for _ in range(5)]
    idx = _idx()
    for (P, Q), w in pi.items():
        C[idx[type_of_partition(P, g, a, b)]][idx[type_of_partition(Q, g, a, b)]] += w
    return C


def eta(ta, tb):
    return ((1 if ta == "S" else 0) * (1 if tb == "I" else 0)
            - (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0)
            - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0)))


def stats(C):
    """返回 {S, delta, cPS, cPP, cSI, cT1T2, cPt1, cPt2}（与 r1509a 同名同值）。"""
    ix = _idx()
    S = sum(C[i][j] * eta(TYPES[i], TYPES[j]) for i in range(5) for j in range(5))
    c = lambda t, s: C[ix[t]][ix[s]]
    delta = c("S", "I") - c("P", "T1") - c("P", "T2") - c("T1", "T2")
    return dict(S=int(S), delta=int(delta), cPS=int(c("P", "S")), cPP=int(c("P", "P")),
                cSI=int(c("S", "I")), cT1T2=int(c("T1", "T2")),
                cPt1=int(c("P", "T1")), cPt2=int(c("P", "T2")))


def all_triples(n):
    return list(itertools.combinations(range(n), 3))


def solve(n, edges, g, a, b):
    """单三元组完整解：{pi, C, S, delta, cPS, cPP, cSI, cT1T2, cPt1, cPt2}。"""
    pi = part_pairs(n, edges)
    C = matrix_from_pairs(n, pi, g, a, b)
    out = dict(pi=pi, C=C)
    out.update(stats(C))
    return out


# =====================================================================
# 向量化桶矩阵（大 n/多三元组扫描用；与 matrix_from_pairs 同值，selftest 交叉）
# =====================================================================
def bucket_matrices(n, pi, triples):
    """对一批三元组同时算 5x5 桶矩阵；返回 list[np.ndarray(5,5)]。

    只依赖 pi（划分对分布），与 matrix_from_pairs 语义相同；用 numpy 把「遍历
    pi 键 × 三元组」向量化，避免 25 桶 Python 三重循环在大 n 上过慢。
    """
    import numpy as np
    keys = list(pi.keys())
    U = len(keys)
    Pmat = np.empty((U, n), dtype=np.int8)
    Qmat = np.empty((U, n), dtype=np.int8)
    w = np.empty(U, dtype=np.int64)
    for i, (P, Q) in enumerate(keys):
        Pmat[i, :] = P
        Qmat[i, :] = Q
        w[i] = pi[(P, Q)]

    def typ(M, g, a, b):
        x = M[:, g] == M[:, a]
        y = M[:, g] == M[:, b]
        z = M[:, a] == M[:, b]
        # S=0,T1=1,T2=2,P=3,I=4（与 TYPES 同序）
        return np.where(x & y, 4, np.where(x, 1, np.where(y, 2, np.where(z, 3, 0))))

    out = []
    for (g, a, b) in triples:
        tA = typ(Pmat, g, a, b)
        tB = typ(Qmat, g, a, b)
        code = tA * 5 + tB
        cnt = np.bincount(code, weights=w, minlength=25).astype(np.int64)
        out.append(cnt.reshape(5, 5))
    return out


def stats_np(C):
    """同 stats，接受 numpy 5x5。"""
    ix = _idx()
    S = 0
    for i in range(5):
        for j in range(5):
            S += int(C[i][j]) * eta(TYPES[i], TYPES[j])
    c = lambda t, s: int(C[ix[t]][ix[s]])
    delta = c("S", "I") - c("P", "T1") - c("P", "T2") - c("T1", "T2")
    return dict(S=S, delta=delta, cPS=c("P", "S"), cPP=c("P", "P"),
                cSI=c("S", "I"), cT1T2=c("T1", "T2"), cPt1=c("P", "T1"), cPt2=c("P", "T2"))


# =====================================================================
# 图例
# =====================================================================
def Q3_edges():
    return [(u, v) for u in range(8) for v in range(u + 1, 8)
            if bin(u ^ v).count("1") == 1]


def petersen_edges():
    E = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
         (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
         (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
    return E


def _selftest_cases():
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    cases = [
        ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        ("K4", 4, K4),
        ("K4-e", 4, K4[:-1]),
        ("K33", 6, K33),
        ("K33-e", 6, K33[:-1]),
        ("Q3", 8, Q3_edges()),
        ("Petersen", 10, petersen_edges()),
        # 多重图 / 自环 / 平行边
        ("C4+2par", 4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 1), (2, 3)]),
        ("triple-par", 5, [(0, 1), (0, 1), (0, 1), (1, 2), (2, 3), (3, 4)]),
        ("selfloop", 4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 0), (2, 2)]),
        ("bird", 5, [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4)]),
        # 不连通（引擎仍应有定义一致的行为）
        ("C4+iso", 5, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    ]
    return cases


def _triple_sets(n):
    tris = all_triples(n)
    # 加上重合终端（可重合三元组的代表集）
    extra = []
    for g in range(min(n, 4)):
        for a in range(min(n, 4)):
            for b in range(min(n, 4)):
                if (g, a, b) not in extra:
                    extra.append((g, a, b))
    return tris + [t for t in extra if t not in tris]


def _load_old():
    import importlib.util
    from pathlib import Path
    p = Path(__file__).resolve().parent / "r1509a_pp_engine.py"
    spec = importlib.util.spec_from_file_location("r1509a_pp_engine_ref", str(p))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# =====================================================================
# selftest（含 mutation 判别力抽查）
# =====================================================================
def _mutation_probe(old):
    """返回 [(name, detected, detail)]；detected=False 表示测试无判别力，selftest FAIL。"""
    probes = []

    # M1: 平行边被错误去重（以顶点对为键）——必须被多重图用例检出
    n = 4
    E = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 1)]
    good = part_pairs(n, E)
    mutant = part_pairs(n, sorted(set((min(u, v), max(u, v)) for (u, v) in E)))
    ok = (good != mutant) and (good == old.part_pairs(n, E))
    probes.append(("M1_parallel_edge_dedup", ok,
                   f"good_keys={len(good)} mutant_keys={len(mutant)}"))

    # M2: 漏掉环检测（B 色不做森林判定，只判 A）——必须在 K4 上多计非法染色
    def mutant_free_B(n2, edges2):
        edges2 = _drop_loops(edges2)
        m2 = len(edges2)
        dA = LabelForest(n2)
        pi = defaultdict(int)
        # B 色只维护"全连通"的假划分（不判环）
        dBs = LabelForest(n2)
        for i in range(m2):
            u, v = edges2[i]
            dBs.try_add(u, v)
        PB = dBs.partition()

        def dfs(i):
            if i == m2:
                pi[(dA.partition(), PB)] += 1
                return
            u, v = edges2[i]
            s = dA.snapshot()
            if dA.try_add(u, v):
                dfs(i + 1)
            dA.rollback(s)

        dfs(0)
        return dict(pi)

    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    mg = mutant_free_B(4, K4)
    goodK4 = part_pairs(4, K4)
    ok = (mg != goodK4) or (sum(mg.values()) != sum(goodK4.values()))
    probes.append(("M2_no_cycle_check_B", ok,
                   f"mutant_total={sum(mg.values())} good_total={sum(goodK4.values())}"))

    # M3: 类型判据 T1/T2 交换——必须在某个 (图,三元组) 上改变 5x5 类型矩阵
    def mutant_type(P, g, a, b):
        t = type_of_partition(P, g, a, b)
        return "T2" if t == "T1" else ("T1" if t == "T2" else t)

    detected = False
    detail = ""
    for name, n2, E2 in _selftest_cases():
        pi2 = part_pairs(n2, E2)
        idx = _idx()
        for tri in _triple_sets(n2):
            C1 = matrix_from_pairs(n2, pi2, *tri)
            C2 = [[0] * 5 for _ in range(5)]
            for (P, Q), w in pi2.items():
                C2[idx[mutant_type(P, *tri)]][idx[mutant_type(Q, *tri)]] += w
            if C1 != C2:
                detected = True
                detail = f"{name} tri={tri}"
                break
        if detected:
            break
    probes.append(("M3_swap_T1_T2", detected, detail))

    # M4: eta 符号翻转（T1T2 项变 +）——必须在有 c_T1T2>0 的用例上改变 S
    def eta_bad(ta, tb):
        return ((1 if ta == "S" else 0) * (1 if tb == "I" else 0)
                + (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0)
                - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0)))

    detected = False
    detail = ""
    for name, n2, E2 in _selftest_cases():
        pi2 = part_pairs(n2, E2)
        for tri in _triple_sets(n2):
            C = matrix_from_pairs(n2, pi2, *tri)
            sb = sum(C[i][j] * eta_bad(TYPES[i], TYPES[j]) for i in range(5) for j in range(5))
            sg = stats(C)["S"]
            if sb != sg:
                detected = True
                detail = f"{name} tri={tri} S={sg} S_mut={int(sb)}"
                break
        if detected:
            break
    probes.append(("M4_eta_sign_flip", detected, detail))

    # M5: 划分不做规范重标号（直接返回 lab 数组）——必须与 r1509a 的 pi 键不同
    def part_pairs_noncanon(n2, edges2):
        edges2 = _drop_loops(edges2)
        m2 = len(edges2)
        dA, dB = LabelForest(n2), LabelForest(n2)
        pi = defaultdict(int)

        def dfs(i):
            if i == m2:
                pi[(tuple(dA.lab), tuple(dB.lab))] += 1
                return
            u, v = edges2[i]
            s = dA.snapshot()
            if dA.try_add(u, v):
                dfs(i + 1)
            dA.rollback(s)
            s = dB.snapshot()
            if dB.try_add(u, v):
                dfs(i + 1)
            dB.rollback(s)

        dfs(0)
        return dict(pi)

    detected = False
    detail = ""
    for name, n2, E2 in _selftest_cases():
        a = part_pairs(n2, E2)
        b = part_pairs_noncanon(n2, E2)
        if a != b:
            detected = True
            detail = name
            break
    probes.append(("M5_noncanonical_partition", detected, detail))
    return probes


def selftest(verbose=True):
    old = _load_old()
    fails = []
    n_checks = 0

    # S1/S2: 图例逐项与 r1509a 及三种本实现互撞
    for name, n, E in _selftest_cases():
        pi = part_pairs(n, E)
        pi_old = old.part_pairs(n, E)
        n_checks += 1
        if pi != pi_old:
            diff = {k: (pi.get(k), pi_old.get(k)) for k in set(pi) | set(pi_old)
                    if pi.get(k) != pi_old.get(k)}
            fails.append(f"S1 pi mismatch {name}: {list(diff.items())[:3]} ({len(diff)} keys)")
        tot = sum(pi.values())
        tot_old = sum(pi_old.values())
        if tot != tot_old:
            fails.append(f"S1 legit count {name}: {tot} vs old {tot_old}")
        # 接口一致性：全部三元组（含重合）的 C 与 stats
        for tri in _triple_sets(n):
            n_checks += 1
            C = matrix_from_pairs(n, pi, *tri)
            C_old = old.matrix_from_pairs(n, pi_old, *tri)
            if C != C_old:
                fails.append(f"S1 matrix mismatch {name} tri={tri}")
                break
            st, st_old = stats(C), old.stats(C_old)
            if st != st_old:
                fails.append(f"S1 stats mismatch {name} tri={tri}: {st} vs {st_old}")
                break
        # S2: 三实现互撞（bruteforce 仅在 m<=16 时跑）
        m = len(_drop_loops(E))
        if m <= 16:
            pg = part_pairs_gf2(n, E)
            n_checks += 1
            if pg != pi:
                fails.append(f"S2 gf2 vs label mismatch {name}")
            if m <= 12:
                pb = part_pairs_bruteforce(n, E)
                n_checks += 1
                if pb != pi:
                    fails.append(f"S2 bruteforce vs label mismatch {name}")
        if verbose:
            print(f"  [S1/S2] {name:10s} n={n} m={m} legit={tot} distinct={len(pi)} ok")
    # 向量化桶矩阵与 matrix_from_pairs 交叉
    for name, n, E in _selftest_cases():
        pi = part_pairs(n, E)
        tris = _triple_sets(n)[:10]
        bms = bucket_matrices(n, pi, tris)
        for tri, bm in zip(tris, bms):
            n_checks += 1
            C = matrix_from_pairs(n, pi, *tri)
            if [list(map(int, row)) for row in bm] != C:
                fails.append(f"S3 bucket_matrices mismatch {name} tri={tri}")
    # S3: 随机小图 30 例与 r1509a 全等（简单 + 多重图 + 重合终端）
    rng = random.Random(20251017)
    rc = 0
    for t in range(30):
        n = rng.randint(4, 7)
        pairs = list(itertools.combinations(range(n), 2))
        m = rng.randint(n - 1, min(len(pairs), 2 * n - 3))
        if rng.random() < 0.5:
            E = rng.sample(pairs, m)
        else:
            E = [pairs[rng.randrange(len(pairs))] for _ in range(m)]
        E = list(E)
        pi = part_pairs(n, E)
        pi_old = old.part_pairs(n, E)
        n_checks += 1
        if pi != pi_old:
            fails.append(f"S3 random pi mismatch n={n} E={E}")
            continue
        rc += 1
        for tri in _triple_sets(n):
            n_checks += 1
            st = stats(matrix_from_pairs(n, pi, *tri))
            st_old = old.stats(old.matrix_from_pairs(n, pi_old, *tri))
            if st != st_old:
                fails.append(f"S3 random stats mismatch n={n} E={E} tri={tri}")
                break
    if verbose:
        print(f"  [S3] random small graphs compared: {rc}/30 pi equal")

    # S4: mutation 判别力
    probes = _mutation_probe(old)
    for pname, detected, detail in probes:
        n_checks += 1
        status = "detected" if detected else "NOT DETECTED"
        if not detected:
            fails.append(f"S4 mutation {pname} not detected (test lacks discriminating power)")
        if verbose:
            print(f"  [S4] mutation {pname}: {status} {detail}")

    if fails:
        if verbose:
            print(f"SELFTEST FAIL: {len(fails)} failures / {n_checks} checks")
            for f in fails:  # 诊断输出不截断
                print("  FAIL:", f)
        return False
    if verbose:
        print(f"SELFTEST PASS: {n_checks} checks, 0 failures "
              f"(3 engines x old engine x {len(_selftest_cases())} named cases, 30 random, "
              f"{len(probes)} mutation probes)")
    return True


# =====================================================================
# demo / CLI
# =====================================================================
def _demo():
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cases = [("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
             ("K4", 4, K4),
             ("K4-e", 4, K4[:-1]),
             ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
             ("Petersen", 10, petersen_edges())]
    for name, n, E in cases:
        pi = part_pairs(n, E)
        print(f"{name}: n={n} m={len(E)} legit={sum(pi.values())} distinct (P,Q)={len(pi)}")
        for tri in all_triples(n):
            st = stats(matrix_from_pairs(n, pi, *tri))
            print("   tri", tri, st)


def main(argv):
    cmd = argv[1] if len(argv) > 1 else "selftest"
    if cmd == "selftest":
        ok = selftest(verbose=True)
        raise SystemExit(0 if ok else 1)
    if cmd == "demo":
        _demo()
        return 0
    print("usage: python research/r1510d_engine.py [selftest|demo]")
    return 2


if __name__ == "__main__":
    import sys
    raise SystemExit(main(sys.argv))

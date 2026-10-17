# -*- coding: utf-8 -*-
"""
显式图上的工具: 采样、CSR、剥叶、森林验证、以及多轮删除算法的有限 n 实现.

注意: 两种 ER 采样模式刻意保留, 因为它们对应不同的既有管线:
  sample_er_edges   G(n,m), m ~ Poisson(cn/2), 无放回均匀边 (slot 解码),
                    供主数值管线 (与随机正则配置模型同源的采样).
  gen_er            G(n,m), m ~ Poisson(cn/2), iid 端点去重,
                    供上界判据检验与标度研究 (与既有结果文件可比).
两者的图分布在统计上一致 (均与 G(n,c/n) 相邻).
"""
import numpy as np


# ----------------------------------------------------------------------------
# 采样
# ----------------------------------------------------------------------------

def slot_to_pairs(slots, n):
    """上三角 slot 索引 -> (i,j). 索引公式: k = i*(2n-1-i)//2 + (j-i-1)."""
    N = n * (n - 1) // 2
    x = (N - 1 - slots).astype(np.int64)
    q = ((1.0 + np.sqrt(1.0 + 8.0 * x)) // 2).astype(np.int64)
    for _ in range(4):
        dec = np.nonzero(q * (q - 1) // 2 > x)[0]
        q[dec] -= 1
        inc = np.nonzero((q + 1) * q // 2 <= x)[0]
        q[inc] += 1
        if len(dec) == 0 and len(inc) == 0:
            break
    i = n - 1 - q
    base = i * (2 * n - 1 - i) // 2
    j = slots - base + i + 1
    assert np.all(i >= 0) and np.all(j > i) and np.all(j < n), "slot decode failure"
    return i.astype(np.int32), j.astype(np.int32)


def sample_er_edges(n, c, rng):
    """G(n,m) 近似 G(n,c/n): m ~ Poisson(cn/2), 均匀 m 条边 (去重采样).

    2026-09-02 修复: 旧版 ``allu[:m]`` 取排序后最小的 m 个 slot —— 1.06m
    个 unique 候选的最小 m 个不是均匀无放回样本 (slot > ~0.943N 的边空间
    被系统性排除, 前 70% 顶点度偏高 ~6%、尾部顶点偏低最多 ~20%; 由
    pipelines/10_ensemble.py E1 分块度诊断抓出). 现改为对候选池做
    permutation 均匀无放回抽取 m 个.
    """
    N = n * (n - 1) // 2
    m = int(rng.poisson(c * n / 2))
    if m == 0:
        return (np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.int32))
    acc = []
    while True:
        cand = rng.integers(0, N, size=int(1.06 * m) + 64)
        acc.append(np.unique(cand))
        allu = np.unique(np.concatenate(acc)) if len(acc) > 1 else acc[0]
        if len(allu) >= m:
            break
    if len(allu) > m:
        allu = allu[rng.permutation(len(allu))[:m]]  # 均匀无放回取 m
    return slot_to_pairs(np.sort(allu), n)


def sample_regular_edges(n, d, rng):
    """配置模型, 拒绝自环/重边 -> 均匀简单 d-正则图."""
    while True:
        stubs = np.repeat(np.arange(n, dtype=np.int64), d)
        rng.shuffle(stubs)
        a = stubs[0::2]
        b = stubs[1::2]
        if (a == b).any():
            continue
        lo = np.minimum(a, b)
        hi = np.maximum(a, b)
        key = lo * n + hi
        if len(np.unique(key)) != len(key):
            continue
        return lo.astype(np.int32), hi.astype(np.int32)


def sample_regular_edges_swap(n, d, rng, nswaps=None):
    """circulant 初值 + 双边交换 (double-edge swap) MCMC -> 渐近均匀简单 d-正则图.

    动机: ``sample_regular_edges`` (纯拒绝采样) 的接受概率约为
    exp(-(d^2-1)/4) —— d=6 时 ~2e-4, d=10 时 ~1e-11, 故 d>=6 实际不可用
    (第 8 轮已知缺陷, 见随机图去环数.md 第四篇 16 节)。双边交换保持度序列与简单性,
    其 Markov 链在简单 d-正则图集合上不可约、非周期、转移对称,
    平稳分布即均匀分布; 默认交换 20m 步 (m=nd/2), 该预算下均匀性
    已由与拒绝采样 (d<=5) 的三角计数/边边缘分布对照验证
    (tests/test_decycling.py::test_regular_swap_*).

    交换规则: 取两条不同边 (a,b),(x,y), 四端点互异; 等概率重连为
    (a,x),(b,y) 或 (a,y),(b,x); 新边已存在则该步拒绝 (自环被端点
    互异条件排除). n <= 2d 的小图直接回退到拒绝采样 (廉价且精确).
    """
    if n * d % 2:
        raise ValueError("n*d 必须为偶数")
    if d >= n:
        raise ValueError("需要 d < n")
    if n <= 2 * d or n < 64:
        return sample_regular_edges(n, d, rng)
    if d % 2 == 1 and n % 2 == 1:
        raise ValueError("d 为奇数时 n 必须为偶数")
    # --- circulant 初值: i 连向 i±1..i±(d//2); d 奇数时再连直径边 i+n/2 ---
    parts = []
    idx = np.arange(n, dtype=np.int64)
    for off in range(1, d // 2 + 1):
        parts.append((idx, (idx + off) % n))
    if d % 2 == 1:
        h = n // 2
        parts.append((idx[:h], idx[:h] + h))
    u = np.concatenate([p[0] for p in parts])
    v = np.concatenate([p[1] for p in parts])
    lo = np.minimum(u, v).astype(np.int64)
    hi = np.maximum(u, v).astype(np.int64)
    key = lo * n + hi
    assert len(np.unique(key)) == len(key), "circulant 初值非简单图"
    m = len(key)
    present = set(key.tolist())
    if nswaps is None:
        nswaps = 20 * m
    for _ in range(nswaps):
        i1 = int(rng.integers(0, m))
        i2 = int(rng.integers(0, m))
        if i1 == i2:
            continue
        a, b = int(lo[i1]), int(hi[i1])
        x, y = int(lo[i2]), int(hi[i2])
        if a == x or a == y or b == x or b == y:
            continue
        if rng.random() < 0.5:
            p, q, r, s = a, x, b, y
        else:
            p, q, r, s = a, y, b, x
        k1 = p * n + q if p < q else q * n + p
        k2 = r * n + s if r < s else s * n + r
        if k1 in present or k2 in present:
            continue
        present.discard(a * n + b)
        present.discard(x * n + y)
        present.add(k1)
        present.add(k2)
        lo[i1], hi[i1] = (p, q) if p < q else (q, p)
        lo[i2], hi[i2] = (r, s) if r < s else (s, r)
    return lo.astype(np.int32), hi.astype(np.int32)


def gen_er(n, c, rng):
    """G(n,m) with m = Poisson(cn/2) (contiguous to G(n,c/n)); simple graph."""
    m = int(rng.poisson(c * n / 2.0))
    u = rng.integers(0, n, size=m)
    v = rng.integers(0, n, size=m)
    ok = u != v
    u, v = u[ok], v[ok]
    key = np.minimum(u, v).astype(np.int64) * n + np.maximum(u, v)
    key = np.unique(key)
    u = (key // n).astype(np.int64)
    v = (key % n).astype(np.int64)
    return u, v


# ----------------------------------------------------------------------------
# CSR 与剥叶
# ----------------------------------------------------------------------------

def build_csr(n, u, v):
    """CSR adjacency of the simple graph with edge list (u, v).

    Built by sorting the directed edge list by source.  (The obvious
    scatter-with-cursor construction is wrong in NumPy: ``pos[a] += 1`` does
    not accumulate when ``a`` has repeated indices, which silently leaves
    uninitialised slots in the neighbour array.)
    """
    src = np.concatenate([u.astype(np.int64), v.astype(np.int64)])
    dst = np.concatenate([v.astype(np.int64), u.astype(np.int64)])
    nbr = dst[np.argsort(src, kind="stable")]
    deg = np.bincount(src, minlength=n).astype(np.int64)
    start = np.zeros(n + 1, dtype=np.int64)
    np.cumsum(deg, out=start[1:])
    assert start[-1] == len(nbr)
    return start, nbr


def peel_core(start, nbr, alive, max_rounds=100000):
    """2-core of the subgraph induced by `alive`.  Returns (core_mask, core_degree).

    分轮剥叶: 每轮一次性删掉当前度数 <= 1 的全部顶点, 并把它们的邻居度数
    减 1 (bincount 计数, 保留重数). 2-核唯一, 故与逐个栈式剥叶结果相同;
    分轮把 O(m) 的 Python 循环换成 O(轮数) 次向量运算.
    `alive` 不会被就地修改.
    """
    n = len(alive)
    alive = np.asarray(alive, dtype=bool).copy()
    cnt = np.diff(start)
    src = np.repeat(np.arange(n, dtype=np.int64), cnt)
    ae = alive[src] & alive[nbr]
    d = np.bincount(src[ae], minlength=n).astype(np.int64)
    d[~alive] = 0
    for _ in range(max_rounds):
        rm = np.flatnonzero(alive & (d <= 1))
        if rm.size == 0:
            break
        alive[rm] = False
        k = cnt[rm]
        tot = int(k.sum())
        if tot:
            starts = np.repeat(start[rm], k)
            offs = np.arange(tot) - np.repeat(np.cumsum(k) - k, k)
            d -= np.bincount(nbr[starts + offs], minlength=n)
        d[rm] = 0
    else:
        raise RuntimeError("peel_core: 剥叶未在 max_rounds 轮内终止")
    return alive, d


def two_core_np(n, ei, ej):
    """大规模纯 numpy 分轮剥叶. 返回 (alive, alive_edges, n_core, m_core,
    deg_core)."""
    alive = np.ones(n, dtype=bool)
    rounds = 0
    while True:
        ae = alive[ei] & alive[ej]
        deg = np.bincount(ei[ae], minlength=n) + np.bincount(ej[ae], minlength=n)
        rm = alive & (deg <= 1)
        c = int(rm.sum())
        if c == 0:
            break
        alive &= ~rm
        rounds += 1
        if rounds > 500:
            raise RuntimeError("peeling did not terminate")
    ae = alive[ei] & alive[ej]
    n_core = int(alive.sum())
    m_core = int(ae.sum())
    deg_core = np.bincount(ei[ae], minlength=n) + np.bincount(ej[ae], minlength=n)
    return alive, ae, n_core, m_core, deg_core


def sorted_excess_bound(deg_core, n_core, m_core, n_total):
    """定理 A: 按核度数降序累计 (d-1) 直至 >= r_C+1 (引理: 超额不等式的强形式).
    d-正则时 t = ceil((n(d-2)/2+1)/(d-1)), d=3 恰为 ceil((n+2)/4) —— 与已知精确值一致."""
    r = m_core - n_core
    d = np.sort(deg_core[deg_core > 0])[::-1].astype(np.int64)
    if len(d) == 0:
        return 0.0
    mass = np.cumsum(d - 1)
    t = int(np.searchsorted(mass, r + 1, side="left")) + 1
    t = min(t, len(d))
    return t / n_total


# ----------------------------------------------------------------------------
# 森林验证 (独立并查集)
# ----------------------------------------------------------------------------

def count_edges_components(u, v, alive):
    """(edges, vertices, components) of the subgraph induced by `alive`."""
    nv = int(alive.sum())
    keep = alive[u] & alive[v]
    eu, ev = u[keep], v[keep]
    ne = len(eu)
    parent = list(range(len(alive)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in zip(eu.tolist(), ev.tolist()):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    comp = len({find(i) for i in range(len(alive)) if alive[i]})
    return ne, nv, comp


def is_forest(u, v, alive):
    """ne == nv - comp ⟺ 无圈. 返回 (ok, ne, nv, comp)."""
    ne, nv, comp = count_edges_components(u, v, alive)
    return ne == nv - comp, ne, nv, comp


# ----------------------------------------------------------------------------
# 有限 n 的多轮删除算法 (产证书)
# ----------------------------------------------------------------------------

def run_multiround_peel(u, v, n, start, nbr, frac=True, tol=0.0):
    """定理 D* 的自适应算法: 反复删除当前核度 >= J 的顶点 (J 自顶向下),
    每轮免费剥叶, 核死即停; frac 时末轮二分搜索所需分数.
    返回 (#deleted, valid, steps, deleted_mask)."""
    alive = np.ones(n, dtype=bool)
    core, cdeg = peel_core(start, nbr, alive)
    alive = core
    deleted = np.zeros(n, dtype=bool)
    steps = []

    def core_after_deleting(sel_extra):
        a2 = alive.copy()
        a2[sel_extra] = False
        c2, d2 = peel_core(start, nbr, a2)
        return c2, d2, int(c2.sum())

    while True:
        cd = cdeg.copy()
        cd[~alive] = 0
        if alive.sum() == 0 or cd.max() < 2:
            break
        J = int(cd.max())
        # 先删度数 > J 的全部
        sel = alive & (cdeg > J)
        # 再决定度恰为 J 的类如何处理
        eqJ = np.flatnonzero(alive & (cdeg == J))
        if len(eqJ) == 0:
            alive[sel] = False
            deleted[sel] = True
            alive, cdeg = peel_core(start, nbr, alive)
            steps.append((J, int(sel.sum()), 0.0))
            continue
        # 是否需要整删 J 类?
        trial = sel | (alive & (cdeg == J))
        if not frac:
            alive[trial] = False
            deleted[trial] = True
            alive, cdeg = peel_core(start, nbr, alive)
            steps.append((J, int(trial.sum()), 1.0))
            continue
        # 二分搜索使核死亡所需的最小分数 theta
        def survives(th):
            k = int(round(th * len(eqJ)))
            kill = sel.copy()
            if k > 0:
                kill[eqJ[:k]] = True
            return core_after_deleting(kill)[2]
        if survives(1.0) > 0:
            theta = 1.0
        else:
            lo, hi = 0.0, 1.0
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                if survives(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            theta = hi
        k = int(round(theta * len(eqJ)))
        kill = sel.copy()
        if k > 0:
            kill[eqJ[:k]] = True
        alive[kill] = False
        deleted[kill] = True
        alive, cdeg = peel_core(start, nbr, alive)
        steps.append((J, int(kill.sum()), theta))
        if alive.sum() == 0:
            break
    ok, ne, nv, comp = is_forest(u, v, ~deleted)
    return int(deleted.sum()), bool(ok), steps, deleted


def cap_cycles(u, v, alive):
    """删掉每个残余独立环的一个端点, 使 alive 诱导子图成为森林.

    次临界判据 nu < 1 只保证残余 2-核为 o(n) (渐近意义下为森林加 O(1) 个
    单环分量), 有限 n 上会剩下少量独立环 (实测 n=6e4 时 1~4 个). 逐个环
    删一个端点即得真正的无圈证书, 额外代价为 O(1) 个顶点, 对密度无贡献.

    返回 (alive, 额外删除数).
    """
    alive = np.asarray(alive, dtype=bool).copy()
    n = len(alive)
    keep = alive[u] & alive[v]
    eu, ev = u[keep], v[keep]
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    extra = 0
    for a, b in zip(eu.tolist(), ev.tolist()):
        ra, rb = find(a), find(b)
        if ra == rb:
            if alive[a]:
                alive[a] = False
                extra += 1
            elif alive[b]:
                alive[b] = False
                extra += 1
        else:
            parent[ra] = rb
    return alive, extra


def degrees_in(startl, nbrl, alivel, n):
    """alive 诱导子图的度数表 (python 列表版)."""
    deg = [0] * n
    for i in range(n):
        if alivel[i]:
            d = 0
            for w in nbrl[startl[i]:startl[i + 1]]:
                if alivel[w]:
                    d += 1
            deg[i] = d
    return deg


def run_multiround_nopeel(u, v, n, start, nbr, use_frac=True, j0=None, nbis=14,
                          rng=None, cap=True):
    """无中间剥叶的迭代删除: 当残余图平均超额度 nu >= 1 时, 删除当前度数为
    最高度类的全部分数 (frac 时二分搜索使 nu < 1 的最小分数). 无 2-核/剥叶
    中间步. 输出为证书 (独立并查集验证无圈).
    另含 '尾截断' 装置: 先删度 > j0 的全部顶点 (代价 <= eps), 之后只剩
    j0-1 轮. cap=True 时末步再逐环删一个端点, 使证书真正无圈 (代价 O(1)).

    返回 (#deleted, valid, steps, residual_cycles, deleted_mask);
    residual_cycles 为封盖**前**的独立环数, 用于检验 '残余为 O(1)' 的预测."""
    alive = [True] * n
    deleted = [False] * n
    startl = start.tolist()
    nbrl = nbr.tolist()
    steps = []
    if rng is None:
        rng = np.random.default_rng(0)

    def nu_of(deg, alive):
        s1 = 0
        s2 = 0
        for i in range(n):
            if alive[i]:
                d = deg[i]
                s1 += d
                s2 += d * (d - 1)
        return s2 / s1 if s1 > 0 else 0.0

    def nu_after(kill):
        a2 = list(alive)
        d2 = list(deg)
        for i in kill:
            a2[i] = False
            d2[i] = 0
            for w in nbrl[startl[i]:startl[i + 1]]:
                if a2[w]:
                    d2[w] -= 1
        return nu_of(d2, a2), a2, d2

    def apply(kill):
        nonlocal deg
        for i in kill:
            alive[i] = False
            deleted[i] = True
            deg[i] = 0
            for w in nbrl[startl[i]:startl[i + 1]]:
                if not deleted[w]:
                    deg[w] -= 1

    deg = degrees_in(startl, nbrl, alive, n)

    if j0 is not None:
        apply([i for i in range(n) if deg[i] > j0])
        steps.append(("trunc", int(sum(deleted)), nu_of(deg, alive)))

    while True:
        nu = nu_of(deg, alive)
        if nu < 1.0:
            break
        J = max(deg[i] for i in range(n) if alive[i])
        if J < 2:
            break
        cls = [i for i in range(n) if alive[i] and deg[i] == J]
        if not cls:
            break
        rng.shuffle(cls)
        if not use_frac:
            apply(cls)
            steps.append((J, len(cls), nu_of(deg, alive)))
            continue
        # 使 nu < 1 的最小分数 theta
        if nu_after(cls)[0] >= 1.0:
            apply(cls)
            steps.append((J, len(cls), nu_of(deg, alive)))
            continue
        lo, hi = 0.0, 1.0
        for _ in range(nbis):
            mid = 0.5 * (lo + hi)
            k = max(1, int(round(mid * len(cls))))
            if nu_after(cls[:k])[0] < 1.0:
                hi = mid
            else:
                lo = mid
        k = max(1, int(round(hi * len(cls))))
        nu2, a2, d2 = nu_after(cls[:k])
        apply(cls[:k])
        steps.append((J, k, nu_of(deg, alive)))
        if nu_of(deg, alive) < 1.0:
            break

    surv = np.logical_not(np.array(deleted))
    _, ne0, nv0, comp0 = is_forest(u, v, surv)
    excess = ne0 - nv0 + comp0               # 封盖前的残余独立环数
    if cap:
        surv, extra = cap_cycles(u, v, surv)
        deleted = ~surv
    ok, ne, nv, comp = is_forest(u, v, surv)
    return int(sum(deleted)), bool(ok), steps, int(excess), np.array(deleted)


# ----------------------------------------------------------------------------
# 邻接表 (供贪心/SA)
# ----------------------------------------------------------------------------

def build_adj(nv, ei, ej):
    adj = [[] for _ in range(nv)]
    for a, b in zip(ei.tolist(), ej.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    return adj

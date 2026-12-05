# -*- coding: utf-8 -*-
"""R1528-B: 3-连通 vs 2-连通 的「存在好边」（CROSS 口径）大样本检验。
numpy 向量化引擎：森林用 DFS+回滚 DSU 枚举，pol() 用位运算 + np.bincount。
对每个图、每对 (e,f)（采样上限 60 对）、所有 g、t∈{2,10,100,1000}：
  好边 = ∃g: CROSS_G(e,f;g) >= 0
统计 no-good 对数，并按 vertex-connectivity（networkx）分组。
"""
import os, json, random, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
try:
    import networkx as nx
except Exception:
    nx = None


class RollbackDSU:
    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n
        self.hist = []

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
        self.hist.append((rb, ra))
        return True

    def rollback(self, mark):
        while len(self.hist) > mark:
            rb, ra = self.hist.pop()
            self.p[rb] = rb
            self.sz[ra] -= self.sz[rb]


def forest_masks(n, E):
    m = len(E)
    dsu = RollbackDSU(n)
    out = []
    cur = []

    def dfs(i, k, mask):
        if i == m or k == n - 1:
            out.append((k, mask))
            return
        # 包含 i
        e = E[i]
        mark = len(dsu.hist)
        if dsu.union(e[0], e[1]):
            dfs(i + 1, k + 1, mask | (1 << i))
            dsu.rollback(mark)
        # 不包含
        dfs(i + 1, k, mask)

    dfs(0, 0, 0)
    return out


class NpEngine:
    def __init__(self, n, E):
        self.n = n
        self.E = [tuple(sorted(e)) for e in E]
        self.m = len(self.E)
        fms = forest_masks(n, self.E)
        self.k = np.array([k for (k, msk) in fms], dtype=np.int64)
        self.mask = np.array([msk for (k, msk) in fms], dtype=np.int64)
        self.idx = {e: i for i, e in enumerate(self.E)}

    def pol(self, include=(), exclude=(), deg_shift=0):
        inc = 0
        for i in include:
            inc |= 1 << i
        exc = 0
        for i in exclude:
            exc |= 1 << i
        sel = ((self.mask & inc) == inc) & ((self.mask & exc) == 0)
        if not sel.any():
            return [0]
        exps = self.k[sel] - len(include) - deg_shift
        if exps.min() < 0:
            keep = exps >= 0
            exps = exps[keep]
            if exps.size == 0:
                return [0]
        cnt = np.bincount(exps, minlength=int(exps.max()) + 1)
        return [int(c) for c in cnt]


def pmul(a, b):
    a = np.array(a, dtype=object)
    b = np.array(b, dtype=object)
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += int(x) * int(y)
    return r


def psub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]


def pval(p, t):
    s = 0
    for c in reversed(p):
        s = s * t + c
    return s


def cross_poly(eng, e, f, g):
    ie, jf, ig = eng.idx[e], eng.idx[f], eng.idx[g]
    B = eng.pol()
    Ae = eng.pol(include=(ie,))
    Af = eng.pol(include=(jf,))
    Cef = eng.pol(include=(ie, jf))
    QG = psub(pmul(Ae, Af), pmul(B, Cef))
    Qp = psub(pmul(eng.pol(include=(ie,), exclude=(ig,)),
                   eng.pol(include=(jf,), exclude=(ig,))),
              pmul(eng.pol(exclude=(ig,)), eng.pol(include=(ie, jf), exclude=(ig,))))
    Qpp = psub(pmul(eng.pol(include=(ie, ig)), eng.pol(include=(jf, ig))),
               pmul(eng.pol(include=(ig,)), eng.pol(include=(ie, jf, ig))))
    num = psub(psub(QG, Qp), [0, 0] + Qpp)
    assert num[0] == 0, ('not divisible', num[:4])
    while len(num) > 1 and num[-1] == 0:
        num.pop()
    return num[1:]


def good_exists(n, E, e, f, ts, cache):
    key = (n, tuple(sorted(tuple(x) for x in E)))
    if key not in cache:
        cache[key] = NpEngine(n, E)
    eng = cache[key]
    gs = [g for g in eng.E if g not in (e, f)]
    if not gs:
        return {t: None for t in ts}
    Cs = [cross_poly(eng, e, f, g) for g in gs]
    return {t: any(pval(C, t) >= 0 for C in Cs) for t in ts}


def K(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def complete_bipartite(a, b):
    return [(i, a + j) for i in range(a) for j in range(b)]


def petersen():
    E = [(i, (i + 1) % 5) for i in range(5)]
    E += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    E += [(i, 5 + i) for i in range(5)]
    return E


def cube():
    E = []
    for i in range(8):
        for b in (1, 2, 4):
            j = i ^ b
            if i < j:
                E.append((i, j))
    return E


def prism(k):
    # C_k × K_2：顶点 i (顶层), k+i (底层)
    E = [(i, (i + 1) % k) for i in range(k)]
    E += [(k + i, k + (i + 1) % k) for i in range(k)]
    E += [(i, k + i) for i in range(k)]
    return E


def rand_conn(n, m, rng, minconn):
    if nx is None:
        return None
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for _ in range(400):
        rng.shuffle(allp)
        E = [tuple(x) for x in allp[:m]]
        if nx.node_connectivity(nx.Graph(E)) >= minconn:
            return [tuple(sorted(e)) for e in E]
    return None


def main():
    rng = random.Random(192837)
    ts = [2, 10, 100, 1000]
    graphs = []
    graphs.append(('K5', 5, K(5)))
    graphs.append(('K33', 6, complete_bipartite(3, 3)))
    graphs.append(('K34', 7, complete_bipartite(3, 4)))
    graphs.append(('K44', 8, complete_bipartite(4, 4)))
    graphs.append(('K6', 6, K(6)))
    graphs.append(('Petersen', 10, petersen()))
    graphs.append(('Cube', 8, cube()))
    for k in (3, 4, 5):
        graphs.append(('Prism%d' % k, 2 * k, prism(k)))
    # 随机 3-连通（稀疏）
    for target in [(8, 13), (8, 14), (9, 14), (9, 15), (10, 16), (10, 17)]:
        n, m = target
        E = rand_conn(n, m, rng, 3)
        if E:
            graphs.append(('R3c_%d_%d' % (n, m), n, E))
    # 2-连通但非 3-连通（对照）
    for target in [(7, 10), (8, 11), (8, 12), (9, 13)]:
        n, m = target
        E = rand_conn(n, m, rng, 2)
        if E and nx is not None and nx.node_connectivity(nx.Graph(E)) == 2:
            graphs.append(('R2c_%d_%d' % (n, m), n, E))
    agg = {}
    rows = []
    cache = {}
    for name, n, E in graphs:
        E = [tuple(sorted(e)) for e in dict.fromkeys(E)]
        if len(E) > 21:
            continue
        conn = nx.node_connectivity(nx.Graph(E)) if nx is not None else -1
        pairs = [(E[i], E[j]) for i in range(len(E)) for j in range(i + 1, len(E))]
        if len(pairs) > 60:
            rng.shuffle(pairs)
            pairs = pairs[:60]
        ng = {t: 0 for t in ts}
        tested = 0
        for (e, f) in pairs:
            r = good_exists(n, E, e, f, ts, cache)
            if r[ts[0]] is None:
                continue
            tested += 1
            for t in ts:
                if r[t] is False:
                    ng[t] += 1
        row = {'name': name, 'n': n, 'm': len(E), 'kappa': int(conn),
               'pairs': tested, 'nogood': {str(t): ng[t] for t in ts}}
        rows.append(row)
        for t in ts:
            a = agg.setdefault('%s' % t, {'kappa_ge3_pairs': 0, 'kappa_ge3_nogood': 0,
                                          'kappa_2_pairs': 0, 'kappa_2_nogood': 0})
            if conn >= 3 and name != 'K4':
                a['kappa_ge3_pairs'] += tested
                a['kappa_ge3_nogood'] += ng[t]
            else:
                a['kappa_2_pairs'] += tested
                a['kappa_2_nogood'] += ng[t]
        print('%-12s n=%2d m=%2d kappa=%d pairs=%d nogood=%s'
              % (name, n, len(E), conn, tested, {str(t): ng[t] for t in ts}))
    print('AGG', json.dumps(agg))
    json.dump({'rows': rows, 'agg': agg},
              open(os.path.join(HERE, 'r1528b_conn.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1528b_conn.json')


if __name__ == '__main__':
    main()
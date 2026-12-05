# -*- coding: utf-8 -*-
"""R1526-A: CL-a 的系数级检验。
CL-a（文档 §4.5，未证）：若 g 与 e,f 均无公共顶点，则 CROSS_G(e,f;g) >= 0。
本脚本用uniform权精确多项式检验：CROSS 由删除-收缩恒等式定义
   Q_G = Q_{G-g} + t*CROSS + t^2 Q_{G/g},   Q_G(e,f)=Z_{G/e}Z_{G/f}-Z_G Z_{G/ef}
检查 (i) 恒等式可除性；(ii) CROSS 的所有 t-系数是否非负（系数级强于值级）。
"""
import os, random, json, itertools
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------- 多项式（整数系数列表，索引 = 次数） ----------------
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def psub(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i in range(n):
        r[i] = (a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)
    return r


def pshift(a, k):
    return [0] * k + a


def pdiv_t(a):
    assert a[0] == 0, 'not divisible by t: %s' % a
    return a[1:]


def pclean(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


# ---------------- 图操作 ----------------
class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        self.p[ra] = rb
        return True


def is_forest(n, E):
    d = DSU(n)
    for (u, v) in E:
        if not d.union(u, v):
            return False
    return True


def norm(E):
    return [tuple(sorted(e)) for e in E]


def Zpoly(n, E):
    """Z_G(t) = sum_{F forest} t^{|F|}（多重边按有标号边计）。"""
    E = norm(E)
    m = len(E)
    coeff = [0] * (m + 1)
    for mask in range(1 << m):
        if bin(mask).count('1') > n - 1:
            continue
        sub = [E[i] for i in range(m) if mask >> i & 1]
        if len(sub) <= n - 1 and is_forest(n, sub):
            coeff[len(sub)] += 1
    return pclean(coeff)


def contract(n, E, e):
    """收缩 e，丢弃自环，返回 (n-1, E')。"""
    x, y = e
    mp = {}
    nxt = 0
    for v in range(n):
        if v == y:
            continue
        mp[v] = nxt
        nxt += 1
    mp[y] = mp[x]
    out = []
    for f in E:
        if tuple(sorted(f)) == e:
            continue
        u2, v2 = mp[f[0]], mp[f[1]]
        if u2 == v2:
            continue  # loop
        out.append((u2, v2))
    return nxt, out


def remove_edge(n, E, e):
    return n, [f for f in E if tuple(sorted(f)) != e]


def Qpoly(n, E, e, f):
    n1, E1 = contract(n, E, e)
    n2, E2 = contract(n, E, f)
    # G/ef
    nA, EA = contract(n, E, e)
    # 需要把 f 映射到 G/e 中：f 的端点在 G 里，收缩后可能变自环
    x, y = f
    mp = {}
    a, b = e
    nxt = 0
    for v in range(n):
        if v == b:
            continue
        mp[v] = nxt
        nxt += 1
    mp[b] = mp[a]
    if mp[x] == mp[y]:
        # f 变成自环：G/ef = G/e（自环不影响森林计数）
        nA2, EA2 = nA, EA
    else:
        nA2, EA2 = contract(nA, EA, tuple(sorted((mp[x], mp[y]))))
    return psub(pmul(Zpoly(n1, E1), Zpoly(n2, E2)),
                pmul(Zpoly(n, E), Zpoly(nA2, EA2)))


def CROSSpoly(n, E, e, f, g):
    Q = Qpoly(n, E, e, f)
    n_g, E_g = remove_edge(n, E, g)
    Qg = Qpoly(n_g, E_g, e, f)
    n_c, E_c = contract(n, E, g)
    # e,f 映射到 G/g：若变自环则视为保留（自环不影响 Z 和 Q 的公式？需处理）
    def mapedge(g1, x, y):
        a, b = g1
        mp = {}
        nxt = 0
        for v in range(n):
            if v == b:
                continue
            mp[v] = nxt
            nxt += 1
        mp[b] = mp[a]
        return (mp[x], mp[y])
    e2 = mapedge(g, e[0], e[1])
    f2 = mapedge(g, f[0], f[1])
    if e2[0] == e2[1] or f2[0] == f2[1]:
        return None  # 该情形不做（g 与 e,f 不交时 e,f 端点不会合并）
    Qc = Qpoly(n_c, E_c, tuple(sorted(e2)), tuple(sorted(f2)))
    num = psub(psub(Q, Qg), pshift(Qc, 2))
    try:
        return pdiv_t(num)
    except AssertionError:
        return 'FAIL'


def rand_graph(n, p, rng):
    E = []
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                E.append((i, j))
    return E


def main():
    rng = random.Random(31415)
    stat = {'tested': 0, 'neg_coeff': 0, 'fail_identity': 0, 'examples': []}
    for n in (5, 6, 7):
        for trial in range(120):
            E = rand_graph(n, rng.choice([0.4, 0.6, 0.8]), rng)
            m = len(E)
            if m < 4 or not is_forest(n, E) and False:
                pass
            if m < 4:
                continue
            # 选 e,f,g：g 与 e,f 均不交
            edges = [tuple(sorted(x)) for x in E]
            for rep in range(3):
                e, f = rng.sample(edges, 2)
                gs = [g for g in edges if g not in (e, f)
                      and not (set(g) & set(e)) and not (set(g) & set(f))]
                if not gs:
                    continue
                g = rng.choice(gs)
                c = CROSSpoly(n, E, e, f, g)
                if c is None:
                    continue
                if c == 'FAIL':
                    stat['fail_identity'] += 1
                    continue
                stat['tested'] += 1
                if any(x < 0 for x in c):
                    stat['neg_coeff'] += 1
                    if len(stat['examples']) < 10:
                        stat['examples'].append({'n': n, 'E': E, 'e': e, 'f': f,
                                                 'g': g, 'CROSS': c})
    print('tested', stat['tested'], 'neg_coeff', stat['neg_coeff'],
          'fail_identity', stat['fail_identity'])
    for ex in stat['examples'][:5]:
        print(ex)
    json.dump(stat, open(os.path.join(HERE, 'r1526a_cl_a.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1526a_cl_a.json')


if __name__ == '__main__':
    main()
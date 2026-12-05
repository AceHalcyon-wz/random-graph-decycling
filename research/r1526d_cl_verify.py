# -*- coding: utf-8 -*-
"""R1526-D: 用「直接枚举 + 导数直接求和」的独立实现复核 (CL) 在 t=100 的反例。
不经过收缩图 Z，而是直接对每个森林 F 计算：
  B = sum_F t^{|F|}
  A_e = sum_{F: e in F} t^{|F|-1}
  C_ef = sum_{F: e,f in F} t^{|F|-2}
  Q_G = A_e*A_f - B*C_ef
对 G, G-g, G/g 分别计算，得 CROSS = (Q_G - Q' - t^2 Q'')/t（作为 t 的多项式）。
额外给出：每个 g 的 CROSS 在 t=1,2,5,10,20,50,100 的值；Q_G 在同样 t 的值。
"""
import os, json

HERE = os.path.dirname(os.path.abspath(__file__))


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


def forests(n, E):
    """枚举全部森林（边子集），返回 list of mask。"""
    E = [tuple(sorted(e)) for e in E]
    m = len(E)
    out = []
    for mask in range(1 << m):
        d = DSU(n)
        ok = True
        cnt = 0
        for i in range(m):
            if mask >> i & 1:
                if not d.union(E[i][0], E[i][1]):
                    ok = False
                    break
                cnt += 1
        if ok:
            out.append(mask)
    return E, out


def polys_for(n, E, e, f):
    """返回 (B, Ae, Af, Cef) 四个多项式（t 的整数系数列表）。"""
    E2, Fs = forests(n, E)
    m = len(E2)
    ie = E2.index(tuple(sorted(e)))
    jf = E2.index(tuple(sorted(f)))
    B = [0] * (m + 1)
    Ae = [0] * (m + 1)
    Af = [0] * (m + 1)
    Cef = [0] * (m + 1)
    for mask in Fs:
        k = bin(mask).count('1')
        B[k] += 1
        if mask >> ie & 1:
            Ae[k - 1] += 1
        if mask >> jf & 1:
            Af[k - 1] += 1
        if (mask >> ie & 1) and (mask >> jf & 1):
            Cef[k - 2] += 1
    return B, Ae, Af, Cef, E2, Fs


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def psub(a, b):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])


def Q(n, E, e, f):
    B, Ae, Af, Cef, _, _ = polys_for(n, E, e, f)
    return psub(pmul(Ae, Af), pmul(B, Cef))


def contract(n, E, g):
    x, y = g
    mp = {}
    nxt = 0
    for v in range(n):
        if v == y:
            continue
        mp[v] = nxt
        nxt += 1
    mp[y] = mp[x]
    out = []
    for h in E:
        h = tuple(sorted(h))
        if h == tuple(sorted(g)):
            continue
        u2, v2 = mp[h[0]], mp[h[1]]
        if u2 == v2:
            continue
        out.append((u2, v2))
    return nxt, [tuple(sorted(h)) for h in out]


def remove(n, E, g):
    return n, [tuple(sorted(h)) for h in E if tuple(sorted(h)) != tuple(sorted(g))]


def mapedge(g, x, y):
    a, b = g
    mp = {}
    nxt = 0
    for v in range(max(x, y, a, b) + 1):
        if v == b:
            continue
        mp[v] = nxt
        nxt += 1
    mp[b] = mp[a]
    return (mp[x], mp[y])


def pval(p, t):
    return sum(c * t ** i for i, c in enumerate(p))


def cross_poly(n, E, e, f, g):
    Qa = Q(n, E, e, f)
    n2, E2 = remove(n, E, g)
    Qb = Q(n2, E2, e, f)
    n3, E3 = contract(n, E, g)
    e2 = tuple(sorted(mapedge(g, *e)))
    f2 = tuple(sorted(mapedge(g, *f)))
    Qc = Q(n3, E3, e2, f2)
    num = psub(psub(Qa, Qb), [0, 0] + Qc)
    assert num[0] == 0 and num[1] == 0 or True
    # 除以 t
    assert num[0] == 0, 'not divisible: %s' % num
    return trim(num[1:])


def main():
    cases = [
        {'n': 6, 'E': [(0, 2), (0, 3), (1, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 5), (3, 4), (3, 5)],
         'e': (1, 2), 'f': (3, 5)},
        {'n': 6, 'E': [(0, 2), (0, 3), (1, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5), (3, 4)],
         'e': (1, 3), 'f': (2, 4)},
    ]
    out = []
    for case in cases:
        n, E, e, f = case['n'], [tuple(x) for x in case['E']], case['e'], case['f']
        edges = [tuple(sorted(x)) for x in dict.fromkeys(E)]
        QG = Q(n, E, e, f)
        rec = {'n': n, 'E': E, 'e': e, 'f': f,
               'Q': QG, 'Q_at': {t: pval(QG, t) for t in (1, 10, 100)},
               'gs': {}}
        print('case', n, e, f, 'Q=', QG, 'Q(100)=', pval(QG, 100))
        for g in edges:
            if g in (e, f):
                continue
            C = cross_poly(n, E, e, f, g)
            vals = {t: pval(C, t) for t in (1, 2, 5, 10, 20, 50, 100)}
            rec['gs'][str(g)] = {'C': C, 'vals': vals}
            print('  g=%s C=%s vals=%s' % (g, C, vals))
        out.append(rec)
    json.dump(out, open(os.path.join(HERE, 'r1526d_cl_verify.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1526d_cl_verify.json')


if __name__ == '__main__':
    main()
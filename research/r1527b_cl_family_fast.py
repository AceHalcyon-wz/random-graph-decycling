# -*- coding: utf-8 -*-
"""R1527-B: (CL′) 族命题的快速多 t 检验（简单图；森林枚举 = 全部边子集 + DSU）。
恒等式（同一森林枚举）：
  B = Σ_F t^{|F|};  Ae = Σ_{e∈F} t^{|F|-1};  Cef = Σ_{e,f∈F} t^{|F|-2}
  Q_G = Ae Af - B Cef
  Q_{G-g}: 只用 g∉F 的森林；Q_{G/g}: 森林含 g，次数分别 -1/-2/-3
  CROSS = (Q_G - Q_{G-g} - t^2 Q_{G/g}) / t
"""
import os, json, random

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


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def psub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]


def pval(p, t):
    s = 0
    for c in reversed(p):
        s = s * t + c
    return s


class Engine:
    def __init__(self, n, E):
        self.n = n
        self.E = [tuple(sorted(e)) for e in E]
        self.m = len(self.E)
        self.forests = []
        for mask in range(1 << self.m):
            d = DSU(n)
            ok = True
            k = 0
            for i in range(self.m):
                if mask >> i & 1:
                    if not d.union(self.E[i][0], self.E[i][1]):
                        ok = False
                        break
                    k += 1
            if ok:
                self.forests.append((k, mask))
        self.idx = {e: i for i, e in enumerate(self.E)}

    def pol(self, include=(), exclude=(), deg_shift=0):
        inc = 0
        for i in include:
            inc |= 1 << i
        exc = 0
        for i in exclude:
            exc |= 1 << i
        out = []
        for (k, mask) in self.forests:
            if (mask & inc) != inc or (mask & exc):
                continue
            d = k - len(include) - deg_shift
            if d < 0:
                continue
            if len(out) <= d:
                out.extend([0] * (d + 1 - len(out)))
            out[d] += 1
        return out


def cross_poly(n, E, e, f, g, cache):
    key = (n, tuple(sorted(tuple(x) for x in E)))
    if key not in cache:
        cache[key] = Engine(n, E)
    eng = cache[key]
    ie, jf, ig = eng.idx[e], eng.idx[f], eng.idx[g]
    B = eng.pol()
    Ae = eng.pol(include=(ie,))
    Af = eng.pol(include=(jf,))
    Cef = eng.pol(include=(ie, jf))
    QG = psub(pmul(Ae, Af), pmul(B, Cef))
    Bp = eng.pol(exclude=(ig,))
    Qp = psub(pmul(eng.pol(include=(ie,), exclude=(ig,)),
                   eng.pol(include=(jf,), exclude=(ig,))),
              pmul(Bp, eng.pol(include=(ie, jf), exclude=(ig,))))
    Bpp = eng.pol(include=(ig,))
    Qpp = psub(pmul(eng.pol(include=(ie, ig)),
                    eng.pol(include=(jf, ig))),
               pmul(Bpp, eng.pol(include=(ie, jf, ig))))
    num = psub(psub(QG, Qp), [0, 0] + Qpp)
    assert num[0] == 0, ('not divisible', num)
    while len(num) > 1 and num[-1] == 0:
        num.pop()
    return num[1:]


def family_check(n, E, e, f):
    S = set(e) | set(f)
    E = [tuple(sorted(x)) for x in E]
    cover = all((set(x) & S) for x in E)
    core = [x for x in E if set(x) <= S]
    allv = set()
    for x in E:
        allv |= set(x)
    outside = allv - S
    att_ok = True
    for w in outside:
        nb = [x for x in E if w in x]
        if len(nb) < 2 or any(not (set(x) & S) for x in nb):
            att_ok = False
    no_outer = all(not set(x) <= outside for x in E)
    return {'family': bool(cover) and len(core) == 6 and att_ok and no_outer,
            'cover': cover, 'core': len(core), 'att': att_ok, 'no_outer': no_outer}


def rand_simple(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    return sorted([tuple(sorted(e)) for e in allp[:min(m, len(allp))]])


def main():
    rng = random.Random(1357911)
    TS = (10, 100, 1000)
    stats = {t: {'pairs': 0, 'exc': 0, 'family': 0, 'viol': []} for t in TS}
    cache = {}
    seen = set()
    for n in (5, 6, 7, 8):
        for trial in range(60):
            m = rng.choice([n, n + 1, n + 2, n + 3, 2 * n - 4, 2 * n - 3, 2 * n - 2])
            if m < n or m > 13:
                continue
            E = rand_simple(n, m, rng)
            key = (n, tuple(E))
            if key in seen:
                continue
            seen.add(key)
            edges = list(E)
            for i in range(len(edges)):
                for j in range(i + 1, len(edges)):
                    e, f = edges[i], edges[j]
                    gs = [g for g in edges if g not in (e, f)]
                    if not gs:
                        continue
                    try:
                        C = {g: cross_poly(n, E, e, f, g, cache) for g in gs}
                    except AssertionError:
                        continue
                    for t in TS:
                        stats[t]['pairs'] += 1
                        if all(pval(C[g], t) < 0 for g in gs):
                            stats[t]['exc'] += 1
                            fc = family_check(n, E, e, f)
                            if fc['family']:
                                stats[t]['family'] += 1
                            elif len(stats[t]['viol']) < 8:
                                stats[t]['viol'].append({'n': n, 'E': E, 'e': e,
                                                         'f': f, **fc})
    out = {}
    for t in TS:
        s = stats[t]
        print('t=%d pairs=%d exceptions=%d family=%d viol=%d'
              % (t, s['pairs'], s['exc'], s['family'], len(s['viol'])))
        for x in s['viol'][:4]:
            print('  VIOL', x)
        out[str(t)] = s
    json.dump(out, open(os.path.join(HERE, 'r1527b_cl_family.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1527b_cl_family.json')


if __name__ == '__main__':
    main()
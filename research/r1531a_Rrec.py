# -*- coding: utf-8 -*-
"""R1531-A: R-递推的「存在系数非负边」检验（(L) 核心 N>=0 的潜在归纳路线）。
定义（uniform 权 t，四终端 u,v,a,b 固定）：
  对每森林 F 取终端划分 π(F) ∈ Π4；Z_π = Σ_F t^{|F|}。
  N = Z_{¬X} Z_{¬Y} - Z_H Z_{BAD}
  X = Z_{D1} - Z_{D2}   （D1={u,a}|{v,b}, D2={u,b}|{v,a}）
  R = N - X^2
递推：R(H) = R(H-e) + t*M_R(e) + t^2*R(H/e)  （e 为非终端边）
检验：R 系数非负（已知）；∃ 非终端边 e 使 M_R(e) 系数全非负。
"""
import os, json, random, itertools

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


def canon_part(comp, terms):
    mp = {}
    out = []
    for t in terms:
        c = comp[t]
        if c not in mp:
            mp[c] = len(mp)
        out.append(mp[c])
    return tuple(out)


def partition_polys(n, E, terms):
    """返回 dict: 终端划分 -> 多项式（系数按 t 幂）。"""
    E = [tuple(sorted(e)) for e in E]
    m = len(E)
    polys = {}
    for mask in range(1 << m):
        d = DSU(n)
        ok = True
        k = 0
        for i in range(m):
            if mask >> i & 1:
                if not d.union(E[i][0], E[i][1]):
                    ok = False
                    break
                k += 1
        if not ok:
            continue
        comp = [d.find(x) for x in range(n)]
        part = canon_part(comp, terms)
        p = polys.setdefault(part, [])
        while len(p) <= k:
            p.append(0)
        p[k] += 1
    return polys


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def psub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def N_X_R(n, E, terms=(0, 1, 2, 3)):
    polys = partition_polys(n, E, terms)
    u, v, a, b = terms[0], terms[1], terms[2], terms[3]

    def cond(part, f):
        return f(part)

    # 终端位置 -> 划分中块号
    Z = [0]
    ZnotX = [0]
    ZnotY = [0]
    ZBAD = [0]
    ZD1 = [0]
    ZD2 = [0]
    for part, p in polys.items():
        Z = padd(Z, p)
        pu, pv, pa, pb = part
        if pu != pv:
            ZnotX = padd(ZnotX, p)
        if pa != pb:
            ZnotY = padd(ZnotY, p)
        if pu != pv and pa != pb:
            blk = {pu: 0, pv: 0}
            if pu == pa and pv == pb:
                ZD1 = padd(ZD1, p)
            elif pu == pb and pv == pa:
                ZD2 = padd(ZD2, p)
            else:
                # all separate
                ZBAD = padd(ZBAD, p)
    Z = trim(Z)
    ZnotX = trim(ZnotX)
    ZnotY = trim(ZnotY)
    ZBAD = trim(ZBAD)
    ZD1 = trim(ZD1)
    ZD2 = trim(ZD2)
    N = psub(pmul(ZnotX, ZnotY), pmul(Z, ZBAD))
    X = psub(ZD1, ZD2)
    R = psub(N, pmul(X, X))
    return N, X, R


def contract(n, E, e, terms):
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
        f = tuple(sorted(f))
        if f == tuple(sorted(e)):
            continue
        a2, b2 = mp[f[0]], mp[f[1]]
        if a2 == b2:
            continue
        out.append((a2, b2))
    nt = tuple(mp[t] for t in terms)
    return nxt, [tuple(sorted(z)) for z in out], nt


def remove(n, E, e):
    return n, [tuple(sorted(f)) for f in E if tuple(sorted(f)) != tuple(sorted(e))], None


def nonneg(p):
    return all(c >= 0 for c in p)


def main():
    rng = random.Random(20261023)
    terms = (0, 1, 2, 3)
    stats = {'graphs': 0, 'R_nonneg': 0, 'has_good_edge': 0, 'no_good': [],
             'no_nonterm_edge': 0}
    tested = 0
    for trial in range(200):
        n = rng.choice([5, 6, 7])
        m = rng.randint(n, min(2 * n, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        nonterm = [(x, y) for (x, y) in E if x not in terms and y not in terms]
        if not nonterm:
            stats['no_nonterm_edge'] += 1
            continue
        stats['graphs'] += 1
        N, X, R = N_X_R(n, E)
        if nonneg(R):
            stats['R_nonneg'] += 1
        good = False
        bad_edges = 0
        for e in nonterm:
            n1, E1, _ = remove(n, E, e)
            N1, X1, R1 = N_X_R(n1, E1)
            n2, E2, t2 = contract(n, E, e, terms)
            N2, X2, R2 = N_X_R(n2, E2, t2)
            num = psub(psub(R, R1), [0, 0] + R2)
            if num[0] != 0:
                continue
            M = trim(num[1:])
            tested += 1
            if nonneg(M):
                good = True
                break
            bad_edges += 1
        if good:
            stats['has_good_edge'] += 1
        else:
            if len(stats['no_good']) < 8:
                stats['no_good'].append({'n': n, 'E': E})
    print('graphs', stats['graphs'], 'R_nonneg', stats['R_nonneg'],
          'has_good_edge', stats['has_good_edge'], 'no_good', len(stats['no_good']))
    print('tested edges', tested, 'no_nonterm_edge graphs', stats['no_nonterm_edge'])
    for x in stats['no_good'][:5]:
        print('NOGOOD', x)
    json.dump(stats, open(os.path.join(HERE, 'r1531a_Rrec.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1531a_Rrec.json')


if __name__ == '__main__':
    main()
"""R1211 类级判决: Delta = c(Z_H - r) + pq - br >= 0 及其简化靶.

类别 (H 的森林 J):
  BAD   u≁v,a≁b,非交叉 (b)     CROSS u≁v,a≁b,交叉 (c)
  Xo    u~v,a≁b (p)            Yo    u≁v,a~b (q)          XY u~v,a~b (r)
恒等式 : Delta = Z_{M/e\\f}Z_{M/f\\e} - Z_{M\\ef}Z_{M/ef}
              = c*(b+c+p+q) + p*q - b*r = c*(Z_H - r) + p*q - b*r
等价概率形: mu(u≁v) mu(a≁b) >= mu(BAD)
靶 (S1): c*Z_H >= r*b                (去掉 pq 项后的硬核)
靶 (S2): c*Z_H + p*q >= r*b          (即 Delta>=0)
"""
import itertools, random, sys
import sympy as sp


def forests(n, edges):
    out = []
    m = len(edges)
    for mask in range(1 << m):
        p = list(range(n))
        def find(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        ok = True
        for i in range(m):
            if mask >> i & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb: ok = False; break
                p[ra] = rb
        if ok: out.append(mask)
    return out


def classes(edges, n, term):
    u, v, a, b = term
    m = len(edges)
    res = {k: [] for k in ('BAD', 'CROSS', 'Xo', 'Yo', 'XY')}
    for F in forests(n, edges):
        p = list(range(n))
        def find(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        for i in range(m):
            if F >> i & 1:
                x, y = edges[i]
                rx, ry = find(x), find(y)
                if rx != ry: p[rx] = ry
        X = find(u) == find(v); Y = find(a) == find(b)
        if X and Y: res['XY'].append(F)
        elif X: res['Xo'].append(F)
        elif Y: res['Yo'].append(F)
        else:
            cu, cv = find(u), find(v)
            cr = (find(a) == cu and find(b) == cv) or (find(a) == cv and find(b) == cu)
            res['CROSS' if cr else 'BAD'].append(F)
    return res


def wsum(mask_list, weights, m):
    s = sp.Integer(0)
    for F in mask_list:
        w = sp.Integer(1)
        for i in range(m):
            if F >> i & 1: w *= weights[i]
        s += w
    return s


def check(edges, n, term, name, symbolic=True, npts=9):
    m = len(edges)
    t = sp.symbols('t', positive=True)
    cls = classes(edges, n, term)
    rng = random.Random(12345)
    pts = [sp.Rational(1, 50), sp.Rational(1, 10), sp.Rational(1, 3), sp.Rational(1, 2),
           sp.Integer(1), sp.Integer(2), sp.Integer(4), sp.Integer(10), sp.Integer(30)]
    weights = [t] * m
    b = wsum(cls['BAD'], weights, m); c = wsum(cls['CROSS'], weights, m)
    p = wsum(cls['Xo'], weights, m); q = wsum(cls['Yo'], weights, m)
    r = wsum(cls['XY'], weights, m)
    A = b + c + p + q + r
    Bv = b + c + q; Cv = b + c + p
    delta = sp.expand(Bv * Cv - A * b)
    ident = sp.expand(c * (A - r) + p * q - b * r)
    S1 = sp.expand(c * A - r * b)
    S2 = sp.expand(c * A + p * q - r * b)
    f = {k: sp.lambdify(t, v, 'math') for k, v in
         (('d', delta), ('i', ident), ('s1', S1), ('s2', S2), ('A', A), ('c', c), ('b', b), ('r', r))}
    okid = sp.expand(delta - ident) == 0
    rows = []
    for x in pts:
        rows.append((float(x), f['d'](float(x)), f['s1'](float(x)), f['s2'](float(x))))
    okd = all(z[1] >= 0 for z in rows); oks1 = all(z[2] >= 0 for z in rows)
    oks2 = all(z[3] >= 0 for z in rows)
    tag = 'OK' if (okid and okd) else 'FAIL'
    print(f"[{name:22s}] m={m:2d} ident={okid} D>0={okd} S1={oks1} S2={oks2} {tag}")
    if not oks1:
        for z in rows:
            if z[2] < 0: print(f"      S1<0 at t={z[0]}: {z[2]:.4g} (Delta={z[1]:.4g})")
    if not okd:
        for z in rows:
            if z[1] < 0: print(f"      Delta<0 at t={z[0]}: {z[1]:.4g}")
    return okid and okd, oks1


def main():
    cases = []
    cases.append(([(0, 1), (1, 2), (2, 3), (3, 0)], 4, (0, 2, 1, 3), 'C4=K4对边'))
    cases.append(([(0, 1), (1, 2), (2, 0)], 3, (0, 1, 1, 2), 'K3 邻边'))
    cases.append(([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)], 6, (0, 3, 1, 4), 'C6 交错'))
    cases.append(([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)], 6, (0, 2, 4, 5), 'C6 稀疏'))
    cases.append(([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 0)], 8, (0, 4, 1, 5), 'C8 交错'))
    cases.append(([(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)], 4, (0, 1, 1, 2), 'K4 邻边'))
    cases.append(([(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)], 4, (0, 1, 2, 3), 'K4 对边2'))
    K33 = [(i, j) for i in range(3) for j in range(3, 6)]
    cases.append((K33, 6, (0, 3, 1, 4), 'K33'))
    cases.append((K33, 6, (0, 3, 0, 4), 'K33 平行终端'))
    K5 = list(itertools.combinations(range(5), 2))
    cases.append((K5, 5, (0, 1, 2, 3), 'K5'))
    P = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
         (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
    cases.append((P, 10, (0, 5, 1, 6), 'Petersen(15e)'))
    cases.append(([(0, 3), (0, 1), (1, 3), (0, 2), (2, 3)], 4, (0, 3, 1, 2), 'theta(1,2,2)'))
    cases.append(([(0, 1), (1, 2), (2, 0), (0, 3), (3, 1)], 4, (0, 1, 2, 3), '两三角共边'))
    cases.append(([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)], 5, (0, 1, 3, 4), '两三角共点'))
    ok = []
    for e, n, t_, nm in cases:
        if len(e) > 16 or len(set(t_)) < 4: continue
        ok.append(check(e, n, t_, nm))
    print('---')
    print('Delta>=0 all:', all(x[0] for x in ok))
    print('S1 all      :', all(x[1] for x in ok))


if __name__ == '__main__':
    main()

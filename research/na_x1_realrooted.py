# -*- coding: utf-8 -*-
"""猜想 X1 判决：Delta(t) = Z_negX*Z_negY - Z_H*Z_BAD 是否实根且全体根 <= 0。
判决 = 决定下一步（真 ⟹ (L) 闭合；假 ⟹ 记录反例形状）。"""
import itertools, numpy as np, sympy as sp


def forests(n, edges):
    out, m = [], len(edges)
    for mask in range(1 << m):
        p = list(range(n))
        ok = True
        for i in range(m):
            if mask >> i & 1:
                a, b = edges[i]
                x, y = a, b
                while p[x] != x: x = p[x]
                while p[y] != y: y = p[y]
                if x == y: ok = False; break
                p[x] = y
        if ok: out.append(mask)
    return out


def delta_poly(edges, n, term, t):
    u, v, a, b = term
    m = len(edges)
    S = {k: 0 for k in ('BAD', 'CROSS', 'Xo', 'Yo', 'XY')}
    for F in forests(n, edges):
        p = list(range(n))
        for i in range(m):
            if F >> i & 1:
                x, y = edges[i]
                while p[x] != x: x = p[x]
                while p[y] != y: y = p[y]
                if x != y: p[x] = y
        def find(z):
            while p[z] != z: z = p[z]
            return z
        X, Y = find(u) == find(v), find(a) == find(b)
        if X and Y: k = 'XY'
        elif X: k = 'Xo'
        elif Y: k = 'Yo'
        else:
            cu, cv = find(u), find(v)
            cr = (find(a) == cu and find(b) == cv) or (find(a) == cv and find(b) == cu)
            k = 'CROSS' if cr else 'BAD'
        S[k] += t ** bin(F).count('1')
    A = S['BAD'] + S['CROSS'] + S['Xo'] + S['Yo'] + S['XY']
    return sp.expand(A * (S['BAD'] + S['CROSS'] + S['Xo']) * 0 + A * 0 + 0) or None, S, A


def poly_of(edges, n, term):
    t = sp.symbols('t')
    _, S, A = delta_poly(edges, n, term, t)
    Bv = S['BAD'] + S['CROSS'] + S['Yo']
    Cv = S['BAD'] + S['CROSS'] + S['Xo']
    D = S['BAD']
    return sp.expand(Bv * Cv - A * D), (S, A)


def judge(edges, n, term, name):
    t = sp.symbols('t')
    D, _ = poly_of(edges, n, term)
    P = sp.Poly(D, t)
    coeff = [float(c) for c in P.all_coeffs()]          # 高次→低次
    # 去掉 t=0 的重根
    deg0 = 0
    while coeff and abs(coeff[-1]) < 1e-12:
        coeff.pop(); deg0 += 1
    if len(coeff) <= 1:
        print(f"[{name:16s}] Delta == 0 (恒等退化)  deg0={deg0}")
        return True
    r = np.roots(coeff)
    im = np.abs(r.imag).max() if len(r) else 0.0
    re = r.real.max() if len(r) else 0.0
    ok = im < 1e-7 * max(1.0, abs(re)) and re <= 1e-9
    print(f"[{name:16s}] deg={P.degree()} t^0重数={deg0} max|Im|={im:.3e} max Re={re:+.3e} "
          f"-> {'实根且<=0 OK' if ok else '**违反 X1**'}")
    return ok


def main():
    t = sp.symbols('t')
    cases = [
        ([(0, 1), (1, 2), (2, 3), (3, 0)], 4, (0, 2, 1, 3), 'C4=K4对边'),
        ([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)], 6, (0, 3, 1, 4), 'C6交错'),
        ([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 0)], 8, (0, 4, 1, 5), 'C8交错'),
        ([(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)], 4, (0, 1, 1, 2), 'K4邻边'),
        ([(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)], 4, (0, 1, 2, 3), 'K4对边2'),
        ([(i, j) for i in range(3) for j in range(3, 6)], 6, (0, 3, 1, 4), 'K33'),
        (list(itertools.combinations(range(5), 2)), 5, (0, 1, 2, 3), 'K5'),
        ([(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
          (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)], 10, (0, 5, 1, 6), 'Petersen'),
        ([(0, 3), (0, 1), (1, 3), (0, 2), (2, 3)], 4, (0, 3, 1, 2), 'theta(1,2,2)'),
        ([(0, 1), (1, 2), (2, 0), (0, 3), (3, 1)], 4, (0, 1, 2, 3), '两三角共边'),
        ([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)], 5, (0, 1, 3, 4), '两三角共点'),
        ([(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (4, 5), (5, 6), (6, 2)], 7, (0, 2, 1, 3), '双环共享路'),
    ]
    res = []
    for e, n, term, nm in cases:
        if len(set(term)) < 4: continue
        res.append(judge(e, n, term, nm))
    print('---')
    print('X1 在测试集上成立:', all(res))


if __name__ == '__main__':
    main()

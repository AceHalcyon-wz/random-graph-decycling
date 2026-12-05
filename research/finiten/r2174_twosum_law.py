# -*- coding: utf-8 -*-
"""R2174 sanity check: exact 2-sum class law with the interface-shift term Y.

Law: H = H1 ∪ H2, V(H1)∩V(H2) = {x,y}, E1∩E2 = ∅, terminals in H1.
  Z_P(H) = (Z2 - X2) Z_P(H1) + X2 * Y_P(H1),
  Y_P(H1) = sum over forests F ⊆ E1 with x~y absent in F, weight t^|F|,
           of 1[class(F ∪ {xy}) = P].
  Consequence: Z_P(H1 ⊕ xy) = Z_P(H1) + t*Y_P  (⊕ = add a parallel copy of xy);
  hence when xy ∉ E1, Y_P = (Z_P(H1+xy) - Z_P(H1))/t  (recovers R2131-A).
Also verify the T_c transfer:
  T_c(H) = Q(s v + X Y), s = Z2 - X2, Q(a,b,c,n,e)=ab+ac+bc+c^2+cn-ne,
and record which triples are Q-neutral (grad Q(v).Y = 0 and Q(Y) = 0), i.e.
where the literal R2131-A prediction s^2 T_c(H1) is exact.
"""
import sys
import sympy as sp

sys.path.insert(0, '.')

t = sp.symbols('t')
KEYS = ('uv', 'vw', 'uw', '1', '5')


def forest_enum(n, E, tr):
    """yield (mask, k, roots) for every forest mask."""
    m = len(E)
    for msk in range(1 << m):
        par = list(range(n))

        def f(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        ok = True
        for i in range(m):
            if msk >> i & 1:
                a, b = E[i]
                ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if ok:
            yield msk, bin(msk).count('1'), [f(x) for x in range(n)]


def cls(r, tr):
    u, v, w = tr
    a, b, c = r[u] == r[v], r[v] == r[w], r[u] == r[w]
    if a and b:
        return '5'
    if a:
        return 'uv'
    if b:
        return 'vw'
    if c:
        return 'uw'
    return '1'


def classes(n, E, tr):
    C = {k: {} for k in KEYS}
    Z = {}
    for msk, k, r in forest_enum(n, E, tr):
        Z[k] = Z.get(k, 0) + 1
        key = cls(r, tr)
        C[key][k] = C[key].get(k, 0) + 1
    return Z, C


def poly(d):
    return sp.expand(sum(c * t ** i for i, c in d.items()))


def zx(n, E, x, y):
    """Z(H2) and X = forests connecting x,y."""
    Z, X = {}, {}
    for msk, k, r in forest_enum(n, E, None):
        Z[k] = Z.get(k, 0) + 1
        if r[x] == r[y]:
            X[k] = X.get(k, 0) + 1
    return poly(Z), poly(X)


def Ypoly(n, E1, tr, x, y):
    """interface-shift counts."""
    Y = {k: {} for k in KEYS}
    for msk, k, r in forest_enum(n, E1, None):
        if r[x] == r[y]:
            continue
        F = [E1[i] for i in range(len(E1)) if msk >> i & 1] + [(x, y)]
        par = list(range(n))

        def f(a):
            while par[a] != a:
                a = par[a]
            return a
        for (a, b) in F:
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
        rr = [f(i) for i in range(n)]
        key = cls(rr, tr)
        Y[key][k] = Y[key].get(k, 0) + 1
    return {k: poly(Y[k]) for k in KEYS}


def Q(a, b, c, n, e):
    return sp.expand(a * b + a * c + b * c + c ** 2 + c * n - n * e)


def run(name, n, E1, E2, tr, x, y):
    E = list(E1) + list(E2)
    Zt, Ct = classes(n, E, tr)                     # true H
    Z1, C1 = classes(n, E1, tr)
    Z2, X2 = zx(n, E2, x, y)
    s = sp.expand(Z2 - X2)
    Y = Ypoly(n, E1, tr, x, y)
    lit = {}
    for k in KEYS:
        Zp, Cp = classes(n, E1 + [(x, y)], tr)     # H1 ⊕ xy (parallel allowed)
        lit[k] = sp.expand((poly(Cp[k]) - poly(C1[k])) / t)
    # exactness of the law (5 classes)
    ok_law = all(sp.expand(poly(Ct[k]) - ((s) * poly(C1[k]) + X2 * Y[k])) == 0 for k in KEYS)
    # Y = (Z(H1+xy)-Z(H1))/t  (multigraph reading)
    ok_y = all(sp.expand(Y[k] - lit[k]) == 0 for k in KEYS)
    # T_c transfer
    v = [poly(C1[k]) for k in ('uv', 'vw', 'uw', '1', '5')]
    Yv = [Y[k] for k in KEYS]
    lhs = sp.expand(Q(*[s * v[i] + X2 * Yv[i] for i in range(5)]))
    rhs = sp.expand(Q(*[poly(Ct[k]) for k in ('uv', 'vw', 'uw', '1', '5')]))
    ok_t = sp.expand(lhs - rhs) == 0
    # Q-neutrality of Y and literal prediction
    grad = [sp.expand(v[1] + v[2]), sp.expand(v[0] + v[2]),
            sp.expand(v[0] + v[1] + 2 * v[2] + v[3]), sp.expand(v[2] - v[4]), sp.expand(-v[3])]
    cross = sp.expand(sum(grad[i] * Yv[i] for i in range(5)))
    qy = sp.expand(Q(*Yv))
    neutral = (cross == 0 and qy == 0)
    pred = sp.expand(s ** 2 * Q(*v))
    tc = sp.expand(Q(*[poly(Ct[k]) for k in ('uv', 'vw', 'uw', '1', '5')]))
    lit_ok = (sp.expand(pred - tc) == 0)
    print('%-16s tr=%s law=%s Y_eq=%s Tproperty=%s cross0=%s Q(Y)0=%s neutral=%s lit_pred_ok=%s'
          % (name, str(tr), ok_law, ok_y, ok_t, cross == 0, qy == 0, neutral, lit_ok))
    return ok_law, ok_y, ok_t, neutral, lit_ok


if __name__ == '__main__':
    n = 5
    dia = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]
    tri012 = [(0, 1), (0, 2), (1, 2)]
    tri013 = [(0, 1), (0, 3), (1, 3)]
    path01 = [(0, 3), (1, 3)]
    path021 = [(0, 2), (1, 2)]
    print('--- diamond, split A: xy=01 in H1 (triangle 012), H2 = path 0-3-1')
    for tr in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]:
        run('diaA', n, tri012, path01, tr, 0, 1)
    print('--- diamond, split B: xy=01 NOT in H1 (path 0-2-1), H2 = triangle 013')
    for tr in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]:
        run('diaB', n, path021, tri013, tr, 0, 1)
    print('--- C4, split: xy=02, H1 = path 0-1-2, H2 = path 0-3-2')
    for tr in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]:
        run('C4', 4, [(0, 1), (1, 2)], [(0, 3), (3, 2)], tr, 0, 2)
    print('--- diamond, split A with length-3 ear: H2 = path 0-3-4-1')
    n2 = 6
    for tr in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]:
        run('ear3', n2, tri012, [(0, 3), (3, 4), (4, 1)], tr, 0, 1)

"""R2149: exact 2-sum law per class + the (Z2,X2) quadratic form and its PSD test.

Law (proved by forest splitting):
    n_P(H) = n_P(H1) * Z2 - n_P^x~y(H1) * X2,
where H = H1 *_xy H2 (2-sum along {x,y}), P a connectivity class of {u,v,w},
and n_P^x~y counts the same-class forests of H1 that connect x and y.
Consequently Delta(H) = A Z2^2 + B Z2 X2 + C X2^2 with
    A = Delta(H1),  C = Delta computed on the x~y-restricted class counts,
so Delta(H) >= 0 for all Z2,X2 >= 0 iff A,C >= 0 and B >= -2 sqrt(AC).
"""
import sys
from itertools import combinations

T = 1  # placeholder for t; we only use t = 1 for the PSD pass


def acyclic(n, E, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def conn(n, E, S, z, w):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return f(z) == f(w)


def cls(n, E, S, tri):
    u, v, w = tri
    x = conn(n, E, S, u, v)
    y = conn(n, E, S, v, w)
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if conn(n, E, S, u, w):
        return 'uw'
    return '1'


CLASSES = ('1', 'uv', 'vw', 'uw', '5')


def counts(n, E, tri, xy=None):
    """return dict: class counts (+ 'any'), Z, X (=forests connecting xy)"""
    out = {c: 0 for c in CLASSES}
    out['any'] = 0
    X = 0
    for r in range(len(E) + 1):
        for S in combinations(range(len(E)), r):
            if not acyclic(n, E, S):
                continue
            out['any'] += 1
            if tri is not None:
                out[cls(n, E, S, tri)] += 1
            if xy and conn(n, E, S, xy[0], xy[1]):
                X += 1
    out['X'] = X
    return out


def counts_xy(n, E, tri, xy):
    """class counts restricted to forests connecting xy, and to those not"""
    sim = {c: 0 for c in CLASSES}
    nsim = {c: 0 for c in CLASSES}
    for r in range(len(E) + 1):
        for S in combinations(range(len(E)), r):
            if not acyclic(n, E, S):
                continue
            c = cls(n, E, S, tri)
            if conn(n, E, S, xy[0], xy[1]):
                sim[c] += 1
            else:
                nsim[c] += 1
    return sim, nsim


def delta_of(cnt):
    n0 = cnt['1']
    p, q, r = cnt['uv'], cnt['vw'], cnt['uw']
    w = cnt['5']
    Z = n0 + p + q + r + w
    return (p + w) * (q + w) + Z * (r + w) - 2 * Z * w


def twosum(n1, E1, n2, E2, x1, y1, x2, y2):
    """identify (x2,y2) -> (x1,y1); returns (n, E)"""
    E = list(E1)
    mp = {x2: x1, y2: y1}
    N = n1
    for v in range(n2):
        if v in (x2, y2):
            continue
        mp[v] = N
        N += 1
    for (a, b) in E2:
        a2, b2 = mp.get(a, a), mp.get(b, b)
        E.append((a2, b2))
    return N, E


def test_law(n1, E1, tri, xy, n2, E2, x2, y2, name):
    c1 = counts(n1, E1, tri, xy)
    c2 = counts(n2, E2, None, (x2, y2))
    sim, nsim = counts_xy(n1, E1, tri, xy)
    N, E = twosum(n1, E1, n2, E2, xy[0], xy[1], x2, y2)
    cH = counts(N, E, tri, None)
    bad = []
    for c in CLASSES:
        lhs = cH[c]
        rhs = c1[c] * c2['any'] - sim[c] * c2['X']
        if lhs != rhs:
            bad.append((c, lhs, rhs))
    print(f'{name}: Z1={c1["any"]} Z2={c2["any"]} X1={c1["X"]} X2={c2["X"]} '
          f'Z_H={cH["any"]} law_mismatch={len(bad)}', flush=True)
    if bad:
        print('   MISMATCH', bad, flush=True)
    A = delta_of(c1)
    C = delta_of(sim) + delta_of({k: sim[k] + nsim[k] for k in CLASSES}) - \
        delta_of(nsim)  # not used; kept explicit below
    C = delta_of(sim)
    # cross coefficient B: Delta(H) as quadratic in (Z2, X2)
    # substitute n_P = n_P(H1) Z2 - sim_P X2 symbolically
    def quad(cnt0, cnts):
        # Delta with n_P = cnt0_P*Z2 - cnts_P*X2 ; return (coef ZZ, ZX, XX)
        # use bilinear expansion of delta_of
        def expand(c0, cs):
            n0 = (c0['1'], -cs['1'])
            p = (c0['uv'], -cs['uv'])
            q = (c0['vw'], -cs['vw'])
            r = (c0['uw'], -cs['uw'])
            w = (c0['5'], -cs['5'])
            Z = [n0[i] + p[i] + q[i] + r[i] + w[i] for i in range(2)]
            # Delta = (p+w)(q+w) + Z(r+w) - 2 Z w
            def mul(a, b):
                return [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[1] * b[1]]
            pw = [p[i] + w[i] for i in range(2)]
            qw = [q[i] + w[i] for i in range(2)]
            rw = [r[i] + w[i] for i in range(2)]
            t1 = mul(pw, qw)
            t2 = mul(Z, rw)
            t3 = mul(Z, w)
            return [t1[0] + t2[0] - 2 * t3[0], t1[1] + t2[1] - 2 * t3[1],
                    t1[2] + t2[2] - 2 * t3[2]]
        return expand(cnt0, cnts)
    co = quad(c1, sim)
    B = co[1]
    print(f'   Delta(H1)=A={A}  C={C}  B={B}  4AC-B^2={4 * A * C - B * B} '
          f'{"OK" if (A >= 0 and C >= 0 and 4 * A * C - B * B >= 0) else "PSD-FAIL"}',
          flush=True)
    return len(bad)


if __name__ == '__main__':
    # H2 options on {x2=0, y2=1}
    P2 = (2, [(0, 1)])
    T2 = (3, [(0, 1), (1, 2), (2, 0)])
    TH = (4, [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)])  # theta-ish on x,y
    bad = 0
    # H1 battery: paths/cycles/triangles with terminals and pair
    H1s = {
        'P4': (4, [(0, 1), (1, 2), (2, 3)]),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        'P5+ch': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 2)]),
        'K4-e': (4, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3)]),
    }
    for nm, (n1, E1) in H1s.items():
        for tri in combinations(range(min(n1, 3)), 3):
            for xy in combinations(range(n1), 2):
                for (n2, E2) in (P2, T2, TH):
                    bad += test_law(n1, E1, tri, xy, n2, E2, 0, 1,
                                    f'{nm} tri={tri} xy={xy} H2={len(E2)}e')
    print('TOTAL law mismatches', bad, flush=True)

# R1863: structure of (BL).  Checks
#  (a) 2*polar = (X Y' + X' Y) - (A W' + A' W) with X=C_uv, Y=C_vw, W=D-E
#  (b) factorisation of (BL) on a battery (trees, unicyclic, dense)
#  (c) per-shell decomposition into BB'-block / E-block / AE-block minus AD-block
import json, random
from sympy import Integer, Poly, symbols, expand, factor, simplify

t = symbols('t')


def types5(n, edges, u, v, w):
    m = len(edges)
    c = [Integer(0)] * 5
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        k = 0
        ok = True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
                k += 1
        if not ok:
            continue
        wgt = t ** k
        uv = find(u) == find(v)
        vw = find(v) == find(w)
        uw = find(u) == find(w)
        if uv and vw:
            c[4] += wgt
        elif uv:
            c[1] += wgt
        elif vw:
            c[2] += wgt
        elif uw:
            c[3] += wgt
        else:
            c[0] += wgt
    return c


def Delta_of(n, edges, u, v, w):
    A, B, Bp, E, D = types5(n, edges, u, v, w)
    Z = A + B + Bp + E + D
    return expand((B + D) * (Bp + D) - Z * (D - E))


def contract(n, edges, g, u, v, w):
    x, y = g
    keep, drop = min(x, y), max(x, y)

    def m(a):
        return keep if a == drop else a

    ne = []
    for (p, q) in edges:
        p2, q2 = m(p), m(q)
        if p2 != q2:
            ne.append((p2, q2))
    verts = sorted(i for i in range(n) if i != drop)
    idx = {a: i for i, a in enumerate(verts)}
    ne = [(idx[p], idx[q]) for (p, q) in ne]
    return n - 1, ne, idx[m(u)], idx[m(v)], idx[m(w)]


def BL(n, edges, g, u, v, w):
    n2, e2, u2, v2, w2 = contract(n, edges + [g], g, u, v, w)
    return expand(Delta_of(n, edges + [g], u, v, w) - Delta_of(n, edges, u, v, w)
                  - t * t * Delta_of(n2, e2, u2, v2, w2)), (n2, e2, u2, v2, w2)


def main():
    rng = random.Random(1863)
    # (a) reformulation check
    ok_all = True
    facs = {}
    blk_bad = 0
    cases = 0
    samples = []
    for it in range(120):
        n = rng.choice([5, 6])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges) - 1, n + 2))
        edges = rng.sample(all_edges, m)
        rest = [e for e in all_edges if e not in edges]
        if not rest:
            continue
        g = rng.choice(rest)
        u, v, w = rng.sample(range(n), 3)
        if len(set(g) & {u, v, w}) == 2:
            continue
        A, B, Bp, E, D = types5(n, edges, u, v, w)
        bl, (n2, e2, u2, v2, w2) = BL(n, edges, g, u, v, w)
        a, b, bp, e, d = types5(n2, e2, u2, v2, w2)
        X = B + E
        Y = Bp + E
        W = D - E
        Xp = b + e
        Yp = bp + e
        Wp = d - e
        reform = expand(2 * bl - (X * Yp + Xp * Y - A * Wp - a * W))
        if reform != 0:
            ok_all = False
            print('REFORM FAIL', expand(reform))
        # blocks
        P_BB = expand(B * bp + b * Bp)
        P_E = expand(B * e + b * E + Bp * e + bp * E + 2 * E * e)
        P_AE = expand(A * e + a * E)
        N_AD = expand(A * d + a * D)
        blk = expand(P_BB + P_E + P_AE - N_AD - bl)
        if blk != 0:
            blk_bad += 1
        # factorisation
        f = factor(bl)
        cases += 1
        facs[str(f)] = facs.get(str(f), 0) + 1
        if len(samples) < 8:
            samples.append({'n': n, 'edges': edges, 'g': g, 'uvw': [u, v, w], 'BL': str(bl), 'factor': str(f)})
    print('reformulation 2*polar = XY\'+X\'Y - AW\' - A\'W :', 'ALL OK' if ok_all else 'FAILED')
    print('block identity check failures:', blk_bad, '/', cases)
    print('\n--- samples ---')
    for s in samples:
        print(json.dumps(s))

    # (b) named factorisations
    print('\n--- named ---')
    named = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'C5+ch': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'K4': (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
    }
    for nm, (n, e) in named.items():
        for g in [(0, 2), (0, 3), (1, 3), (2, 4)]:
            if max(g) >= n or g in e and nm != 'C5+ch':
                pass
            if max(g) >= n or g in e:
                continue
            u, v, w = 0, 1, 2
            if len(set(g) & {u, v, w}) == 2:
                continue
            bl, (n2, e2, u2, v2, w2) = BL(n, e, g, u, v, w)
            print('%-6s g=%s  BL = %s' % (nm, g, bl))
            print('        factor =', factor(bl))

    # (c) per-shell table for C5 + chord (0,2)
    n, e = 5, [(i, (i + 1) % 5) for i in range(5)]
    g = (0, 2)
    u, v, w = 0, 1, 2
    A, B, Bp, E, D = types5(n, e, u, v, w)
    n2, e2, u2, v2, w2 = contract(n, e + [g], g, u, v, w)
    a, b, bp, e_, d = types5(n2, e2, u2, v2, w2)
    print('\nC5 (0,1,2) counts:', [str(x) for x in (A, B, Bp, E, D)])
    print('C5/(0,2) counts:', [str(x) for x in (a, b, bp, e_, d)])
    P_BB = expand(B * bp + b * Bp)
    P_E = expand(B * e_ + b * E + Bp * e_ + bp * E + 2 * E * e_)
    P_AE = expand(A * e_ + a * E)
    N_AD = expand(A * d + a * D)
    print('BB-block =', P_BB)
    print('E-block  =', P_E)
    print('AE-block =', P_AE)
    print('AD-block =', N_AD)
    print('BL       =', expand(P_BB + P_E + P_AE - N_AD))


if __name__ == '__main__':
    main()

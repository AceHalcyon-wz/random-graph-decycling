# R1861: reduce coefficientwise (M1) to a bilinear statement.
# For an edge g with at most one terminal endpoint:
#   n_tau(G+g) = n_tau(G) + t*n_tau(G/g)      (contraction preserves the terminal partition)
# hence  Delta(G+g) - Delta(G) = 2t*B(c,c') + t^2*Delta(G/g),  and (M1)<= follows if
#   (BL)  Delta(G+g) - Delta(G) - t^2*Delta(G/g) >= 0 coefficientwise
# together with Delta(G/g) >= 0 (induction on n).
# Terminal-pair edges g=(u,v) are handled by the explicit jump
#   c(G+g) = c(G) + (-A, +A, 0, 0, B'+E).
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
    keep = min(x, y)
    drop = max(x, y)

    def m(a):
        return keep if a == drop else a

    ne = []
    for (p, q) in edges:
        p2, q2 = m(p), m(q)
        if p2 != q2:
            ne.append((p2, q2))
    # relabel vertices to 0..n-2 preserving terminal identity
    verts = sorted(set([i for i in range(n) if i != drop]))
    idx = {a: i for i, a in enumerate(verts)}
    ne = [(idx[p], idx[q]) for (p, q) in ne]
    return n - 1, ne, idx[m(u)], idx[m(v)], idx[m(w)]


def vec(p, deg):
    P = Poly(expand(p), t)
    return [int(P.coeff_monomial(t ** k)) for k in range(deg + 1)]


def main():
    rng = random.Random(1861)
    deg = 18
    rec_ok = 0
    bl_bad = 0
    cases = 0
    bad = []
    tp_cases = 0
    tp_bad = 0
    for _ in range(300):
        n = rng.choice([5, 6, 7])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges) - 1, n + 3))
        edges = rng.sample(all_edges, m)
        rest = [e for e in all_edges if e not in edges]
        if not rest:
            continue
        g = rng.choice(rest)
        u, v, w = rng.sample(range(n), 3)
        Dg = Delta_of(n, edges, u, v, w)
        Dgg = Delta_of(n, edges + [g], u, v, w)
        # check the type recursion for g with at most one terminal endpoint
        if sum(1 for z in g if z in (u, v, w)) <= 1:
            n2, e2, u2, v2, w2 = contract(n, edges + [g], g, u, v, w)
            c1 = types5(n, edges, u, v, w)
            c2 = types5(n2, e2, u2, v2, w2)
            c3 = types5(n, edges + [g], u, v, w)
            ok = all(expand(c3[i] - c1[i] - t * c2[i]) == 0 for i in range(5))
            rec_ok += 1 if ok else 0
            if not ok:
                print('RECURSION FAIL', n, edges, g, (u, v, w))
            Dcont = Delta_of(n2, e2, u2, v2, w2)
            bl = expand(Dgg - Dg - t * t * Dcont)
            cases += 1
            vb = vec(bl, deg)
            if min(vb) < 0:
                bl_bad += 1
                if len(bad) < 4:
                    bad.append({'n': n, 'edges': edges, 'g': g, 'uvw': [u, v, w], 'BL': str(bl), 'vec': vb})
        else:
            tp_cases += 1
            inc = expand(Dgg - Dg)
            if min(vec(inc, deg)) < 0:
                tp_bad += 1
    print('contraction recursion verified: %d cases' % rec_ok)
    print('(BL) coefficientwise failures: %d / %d' % (bl_bad, cases))
    print('terminal-pair increments: bad %d / %d' % (tp_bad, tp_cases))
    for b in bad:
        print('BL FAIL:', json.dumps(b))

    # terminal-pair jump, symbolic: c -> c + (-A, A, 0, 0, Bp+E)
    A, B, Bp, E, DZ = symbols('A B Bp E D')
    Q = B * Bp + B * E + Bp * E + E ** 2 + A * E - A * DZ
    A2, B2, Bp2, E2, D2 = A - A, B + A, Bp, E, DZ + (Bp + E)
    Q2 = B2 * Bp2 + B2 * E2 + Bp2 * E2 + E2 ** 2 + A2 * E2 - A2 * D2
    inc = expand(Q2 - Q)
    print('\nterminal-pair increment (symbolic) =', inc)
    print('factored:', factor(inc))
    # sanity: Delta as quadratic form in counts
    Zc = A + B + Bp + E + DZ
    print('Delta = (B+D)(Bp+D) - Z(D-E) expands to:',
          expand((B + DZ) * (Bp + DZ) - Zc * (DZ - E) - Q))
    # direct check of the jump on a concrete graph (K4, g=(0,1))
    for nm, (n, e) in [('K4', (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])),
                       ('house', (5, [(0, 1), (1, 2), (2, 3), (3, 0), (1, 4), (2, 4)]))]:
        pass
    n, e = 4, [(0, 2), (1, 2), (2, 3)]
    u, v, w = 0, 1, 3
    c0 = types5(n, e, u, v, w)
    c1 = types5(n, e + [(0, 1)], u, v, w)
    print('\npath 0-2-1 plus (2,3), terminals 0,1,3; add g=(0,1):')
    print(' before', [str(x) for x in c0])
    print(' after ', [str(x) for x in c1])
    print(' predicted jump (-A, +A, 0, 0, Bp+E) =', [str(-c0[0]), str(c0[0]), '0', '0', str(expand(c0[2] + c0[3]))])


if __name__ == '__main__':
    main()

# R1860: test (M1) coefficientwise:  Delta(G+g) - Delta(G) >= 0 shell by shell?
# and Delta >= 0 coefficientwise; plus the structural split D vs E.
import json, random
from sympy import Integer, Poly, symbols, expand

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


def Delta(n, edges, u, v, w):
    A, B, Bp, E, D = types5(n, edges, u, v, w)
    Z = A + B + Bp + E + D
    return expand((B + D) * (B + D) * 0 + (B + D) * (Bp + D) - Z * (D - E)), (A, B, Bp, E, D, Z)


def vec(p, deg):
    P = Poly(expand(p), t)
    return [int(P.coeff_monomial(t ** k)) for k in range(deg + 1)]


def main():
    rng = random.Random(1860)
    deg = 16
    bad_m1 = 0
    bad_delta = 0
    cases = 0
    worst = []
    for _ in range(400):
        n = rng.choice([4, 5, 6, 7])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges) - 1, n + 3))
        edges = rng.sample(all_edges, m)
        rest = [e for e in all_edges if e not in edges]
        if not rest:
            continue
        g = rng.choice(rest)
        u, v, w = rng.sample(range(n), 3)
        D1, _ = Delta(n, edges, u, v, w)
        D2, _ = Delta(n, edges + [g], u, v, w)
        diff = expand(D2 - D1)
        cases += 1
        vd = vec(diff, deg)
        if min(vd) < 0:
            bad_m1 += 1
            if len(worst) < 5:
                worst.append({'n': n, 'edges': edges, 'g': g, 'uvw': [u, v, w], 'diff': str(diff), 'vec': vd})
        vD = vec(D1, deg)
        if min(vD) < 0:
            bad_delta += 1
    print('cases', cases, ' coeffwise (M1) failures', bad_m1, ' coeffwise Delta<0 failures', bad_delta)
    for w in worst:
        print(json.dumps(w))
    # named check
    G = {}
    G['C5'] = (5, [(i, (i + 1) % 5) for i in range(5)])
    G['K4'] = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    G['Petersen'] = (10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5),
                          (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)])
    G['K33'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    print('\n--- Delta coefficient vectors (named) ---')
    for nm, (n, e) in G.items():
        D1, (A, B, Bp, E, Dd, Z) = Delta(n, e, 0, 1, 2)
        print(nm, 'Delta =', D1)
        print('   coeffs', vec(D1, 2 * n + 2))
        # is D-E coefficientwise nonneg?
        print('   (D-E) coeffs', vec(Dd - E, 2 * n + 2)[:8])
    # sanity: Delta(H+g)-Delta(H) = (H2) + t*Delta(H/g) type recursion via direct computation
    # check that adding an edge to a TREE with the chord giving a cycle works (unicyclic)
    print('\n--- trees grown to unicyclic ---')
    for _ in range(6):
        n = rng.choice([5, 6])
        # random tree
        perm = list(range(n))
        rng.shuffle(perm)
        tree = []
        for i in range(1, n):
            j = rng.randint(0, i - 1)
            tree.append((min(perm[i], perm[j]), max(perm[i], perm[j])))
        rest = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in tree]
        g = rng.choice(rest)
        u, v, w = rng.sample(range(n), 3)
        D1, _ = Delta(n, tree, u, v, w)
        D2, _ = Delta(n, tree + [g], u, v, w)
        print('n=%d tree=%s g=%s uvw=%s  Delta(T)=%s  Delta(T+g)=%s  diff coeffs=%s'
              % (n, tree, g, (u, v, w), D1, D2, vec(expand(D2 - D1), 2 * n)))


if __name__ == '__main__':
    main()

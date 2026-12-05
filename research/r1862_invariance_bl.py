# R1862: (i) Delta is INVARIANT under adding an edge between two terminals;
#       (ii) (BL): Delta(G+g)-Delta(G)-t^2 Delta(G/g) >= 0 coefficientwise, heavy gate;
#       (iii) the induction schema: Delta(G) >= Delta(T) for a spanning tree T.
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


def vec(p, deg):
    P = Poly(expand(p), t)
    return [int(P.coeff_monomial(t ** k)) for k in range(deg + 1)]


def rand_tree(n, rng):
    perm = list(range(n))
    rng.shuffle(perm)
    e = []
    for i in range(1, n):
        j = rng.randint(0, i - 1)
        e.append((min(perm[i], perm[j]), max(perm[i], perm[j])))
    return e


def main():
    rng = random.Random(1862)
    deg = 18
    # (i) invariance under terminal-pair addition
    inv_bad = 0
    inv_cases = 0
    # (ii) (BL)
    bl_bad, bl_cases = 0, 0
    bl_fail = []
    for it in range(400):
        n = rng.choice([4, 5, 6, 7, 8])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges) - 1, n + 5))
        edges = rng.sample(all_edges, m)
        rest = [e for e in all_edges if e not in edges]
        if not rest:
            continue
        u, v, w = rng.sample(range(n), 3)
        g = rng.choice(rest)
        Dg = Delta_of(n, edges, u, v, w)
        Dgg = Delta_of(n, edges + [g], u, v, w)
        tp = set(g) == set((u, v)) or set(g) == set((v, w)) or set(g) == set((u, w))
        if tp:
            inv_cases += 1
            if expand(Dgg - Dg) != 0:
                inv_bad += 1
                print('INVARIANCE FAIL', n, edges, g, (u, v, w), expand(Dgg - Dg))
        else:
            n2, e2, u2, v2, w2 = contract(n, edges + [g], g, u, v, w)
            Dc = Delta_of(n2, e2, u2, v2, w2)
            bl = expand(Dgg - Dg - t * t * Dc)
            bl_cases += 1
            if min(vec(bl, deg)) < 0:
                bl_bad += 1
                if len(bl_fail) < 3:
                    bl_fail.append({'n': n, 'edges': edges, 'g': g, 'uvw': [u, v, w], 'BL': str(bl)})
    print('terminal-pair invariance: bad %d / %d' % (inv_bad, inv_cases))
    print('(BL) coefficientwise: bad %d / %d' % (bl_bad, bl_cases))
    for b in bl_fail:
        print('BL FAIL:', json.dumps(b))

    # (iii) induction schema: Delta(G) >= Delta(T) for a spanning tree
    sch_bad, sch_cases = 0, 0
    for _ in range(120):
        n = rng.choice([4, 5, 6])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges), n + 3))
        edges = rng.sample(all_edges, m)
        T = rand_tree(n, rng)
        Tset = [e for e in T if e in edges or True]
        u, v, w = rng.sample(range(n), 3)
        # only use the tree if it is a subgraph of the graph
        Tsub = [e for e in T if e in edges]
        if len(Tsub) != n - 1:
            continue
        sch_cases += 1
        if min(vec(expand(Delta_of(n, edges, u, v, w) - Delta_of(n, Tsub, u, v, w)), deg)) < 0:
            sch_bad += 1
    print('schema Delta(G) >= Delta(T): bad %d / %d' % (sch_bad, sch_cases))

    # named dense spot checks of (BL) with several terminals
    named = {
        'K5': (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        'K6': (6, [(i, j) for i in range(6) for j in range(i + 1, 6)]),
        'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        'octa': (6, [(i, 3 + j) for i in range(3) for j in range(3)] +
                 [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)]),
    }
    print('\n--- named (BL) spot checks ---')
    for nm, (n, e) in named.items():
        for (u, v, w) in [(0, 1, 2), (0, 3, 4)]:
            if max(u, v, w) >= n:
                continue
            base = e[:-1]
            g = e[-1]
            if set(g) & {u, v, w}:
                g = e[0]
                base = e[1:]
            n2, e2, u2, v2, w2 = contract(n, e, g, u, v, w)
            bl = expand(Delta_of(n, e, u, v, w) - Delta_of(n, base, u, v, w) - t * t * Delta_of(n2, e2, u2, v2, w2))
            print('%-6s uvw=%s g=%s  (BL) mincoef=%d' % (nm, (u, v, w), g, min(vec(bl, deg))))
    # one explicit BL polynomial for the record
    n, e = 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    u, v, w = 0, 1, 2
    g = (0, 2)
    n2, e2, u2, v2, w2 = contract(n, e + [g], g, u, v, w)
    bl = expand(Delta_of(n, e + [g], u, v, w) - Delta_of(n, e, u, v, w) - t * t * Delta_of(n2, e2, u2, v2, w2))
    print('\nC5 + chord (0,2), terminals (0,1,2):  (BL) =', bl)
    print('   Delta(C5) =', Delta_of(n, e, u, v, w))
    print('   Delta(C5+g) =', Delta_of(n, e + [g], u, v, w))
    print('   Delta((C5+g)/(0,2)) =', Delta_of(n2, e2, u2, v2, w2))


if __name__ == '__main__':
    main()

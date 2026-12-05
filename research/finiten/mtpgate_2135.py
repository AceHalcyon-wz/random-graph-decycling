"""R2135 gate: rebuild the multivariate MTP gate with CORRECT class labels (D-349 fix).

For a graph H (multigraph allowed) and a triple (u,v,w), compute the five class sums as
multivariate polynomials in the edge weights (monomial = frozenset of edge indices) by
enumerating forests, then form
    T = R^uv R^vw + Z R^uw - 2 Z R^uvw      (R^xy = sum over forests connecting x,y)
and check EVERY coefficient is >= 0.  This is the true MTP statement (D-355 normal form).
Random graphs n=6..8 with m<=11, plus named 3-connected graphs.
"""
import sys, random
from itertools import combinations
sys.path.insert(0, '.')


def forests(n, E):
    out = []
    for r in range(len(E) + 1):
        for S in combinations(range(len(E)), r):
            par = list(range(n))

            def f(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x
            ok = True
            for i in S:
                a, b = E[i]
                ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            if ok:
                out.append(frozenset(S))
    return out


def class_sums(n, E, u, v, w):
    Fs = forests(n, E)
    Z = {}
    R = {(u, v): {}, (v, w): {}, (u, w): {}}
    D = {}
    for F in Fs:
        par = list(range(n))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i in F:
            a, b = E[i]
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
        key = F
        Z[key] = Z.get(key, 0) + 1
        for (x, y) in R:
            if f(x) == f(y):
                R[(x, y)][key] = R[(x, y)].get(key, 0) + 1
        if f(u) == f(v) == f(w):
            D[key] = D.get(key, 0) + 1
    return Z, R, D, len(Fs)


def mul(P, Q, limit=None):
    out = {}
    for a, ca in P.items():
        for b, cb in Q.items():
            if limit is not None and len(a | b) > limit:
                continue
            k = a | b
            out[k] = out.get(k, 0) + ca * cb
    return {k: c for k, c in out.items() if c}


def check(n, E, u, v, w):
    Z, R, D, nf = class_sums(n, E, u, v, w)
    AB = mul(R[(u, v)], R[(v, w)])
    ZC = mul(Z, R[(u, w)])
    ZD = mul(Z, D)
    T = {}
    for k, c in AB.items():
        T[k] = T.get(k, 0) + c
    for k, c in ZC.items():
        T[k] = T.get(k, 0) + c
    for k, c in ZD.items():
        T[k] = T.get(k, 0) - 2 * c
    T = {k: c for k, c in T.items() if c}
    neg = [(k, c) for k, c in T.items() if c < 0]
    return T, neg, nf


NAMED = {
    'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
    'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
    'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)]),
    'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
    'C6': (6, [(i, (i + 1) % 6) for i in range(6)]),
    'K5-e': (5, [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) != (0, 1)]),
    'K23': (5, [(a, 2 + b) for a in range(2) for b in range(3)]),
    'W5': (6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)] + [(i, 5) for i in range(5)]),
}

if __name__ == '__main__':
    random.seed(2135)
    tot = 0
    bad = 0
    minc = 0
    for name, (n, E) in NAMED.items():
        E = list(E)
        triples = [(a, b, c) for a in range(n) for b in range(n) for c in range(n)
                   if len({a, b, c}) == 3]
        random.shuffle(triples)
        for (u, v, w) in triples[:6]:
            T, neg, nf = check(n, E, u, v, w)
            tot += 1
            if neg:
                bad += 1
                print(f'  NEG {name} ({u},{v},{w}) nf={nf} examples={neg[:2]}')
            else:
                mn = min(T.values())
                minc = min(minc, mn)
        print(f'{name}: forests check done, triples so far {tot}, negatives {bad}')
    # random graphs n=6,7 with m = n+2 .. n+4
    for trial in range(14):
        n = random.choice([6, 7])
        m = random.randint(n + 1, min(n + 4, 11))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        random.shuffle(allp)
        E = allp[:m]
        triples = [(a, b, c) for a in range(n) for b in range(n) for c in range(n)
                   if len({a, b, c}) == 3]
        random.shuffle(triples)
        for (u, v, w) in triples[:3]:
            T, neg, nf = check(n, E, u, v, w)
            tot += 1
            if neg:
                bad += 1
                print(f'  NEG rand n={n} m={m} ({u},{v},{w}) E={E} nf={nf} ex={neg[:2]}')
    print(f'TOTAL triples={tot} with-negative={bad} min-coefficient={minc}')

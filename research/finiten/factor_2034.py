"""R2034: four-way factorization  Delta_ef = b_e b_f - a c  (a=Z_{G/ef}, c=Z_{G-e-f},
b_e=Z_{(G/e)-f}, b_f=Z_{(G/f)-e}),  and matroid scope tests
(U_{3,5} vs binary Fano F7 / F7* / random GF(2) matroids / K4 cycle matroid).

Convention: e,f unweighted; every other edge = one formal variable.
Delta = Z_{G/e} Z_{G/f} - Z_G Z_{G/ef}.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import forests_masks, poly_of_forests, pmul_dict, psub_dict, delta_multivar

# ---------------- graph side ----------------

def poly_after(n, edges, cont, dele, slot, nvar):
    """forest polynomial of graph after contracting edge-set cont and deleting edge-set dele."""
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in cont:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: i for i, v in enumerate(verts)}
    E2, K2 = [], []
    for i, (a, b) in enumerate(edges):
        if i in cont or i in dele:
            continue
        x, y = idx[find(a)], idx[find(b)]
        if x == y:
            continue
        E2.append((x, y))
        K2.append(i)
    masks = forests_masks(len(verts), E2)
    return poly_of_forests(masks, K2, slot, nvar)


def factor_check(n, edges, ie, jf):
    allidx = [i for i in range(len(edges)) if i not in (ie, jf)]
    slot = {e: k for k, e in enumerate(allidx)}
    nv = len(allidx)
    D = delta_multivar(n, edges, ie, jf)
    a = poly_after(n, edges, {ie, jf}, set(), slot, nv)
    c = poly_after(n, edges, set(), {ie, jf}, slot, nv)
    be = poly_after(n, edges, {ie}, {jf}, slot, nv)
    bf = poly_after(n, edges, {jf}, {ie}, slot, nv)
    rhs = psub_dict(pmul_dict(be, bf), pmul_dict(a, c))
    return D == rhs, D


C3 = [(0, 1), (1, 2), (2, 0)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
P5 = [(0, 1), (1, 2), (2, 3), (3, 4)]
DUMBBELL = [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 3)]
K14 = [(0, 1), (0, 2), (0, 3), (0, 4)]


# ---------------- matroid side ----------------

def gf2_rank(vecs):
    basis = {}
    r = 0
    for v in vecs:
        x = v
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b]
            else:
                basis[b] = x
                r += 1
                break
    return r


def make_rfun_binary(cols):
    def rf(S):
        return gf2_rank([cols[i] for i in S])
    return rf


def matroid_delta(rfun, E, ie, jf):
    """Delta for an abstract matroid given only its rank oracle rfun(S)."""
    rest = [x for x in E if x not in (ie, jf)]
    slot = {x: k for k, x in enumerate(rest)}
    nv = len(rest)
    r0 = rfun({ie, jf})

    def fam(mode):
        out = []
        for r in range(len(rest) + 1):
            for T in itertools.combinations(rest, r):
                T = set(T)
                if mode == 'a':
                    ok = (len(T) == rfun(T | {ie, jf}) - r0)
                elif mode == 'be':
                    ok = (len(T) == rfun(T | {ie}) - rfun({ie}))
                elif mode == 'bf':
                    ok = (len(T) == rfun(T | {jf}) - rfun({jf}))
                elif mode == 'c':
                    ok = (len(T) == rfun(T))
                if ok:
                    out.append(T)
        return out

    def poly(fs):
        d = defaultdict(int)
        for T in fs:
            key = [0] * nv
            for x in T:
                key[slot[x]] += 1
            d[tuple(key)] += 1
        return dict(d)

    A = poly(fam('a'))
    C = poly(fam('c'))
    BE = poly(fam('be'))
    BF = poly(fam('bf'))
    return psub_dict(pmul_dict(BE, BF), pmul_dict(A, C)), (A, BE, BF, C)


def gf2_columns(nvec, ncols, seed):
    rng = random.Random(seed)
    cols = []
    for _ in range(ncols):
        cols.append(rng.getrandbits(nvec) | 1)  # ensure nonzero
    return cols


if __name__ == '__main__':
    print('--- A. graph factorization Delta = b_e b_f - a c ---')
    tests = [
        ('C3', 3, C3, 0, 1),
        ('C4', 4, C4, 0, 1),
        ('K4', 4, K4, 0, 3),
        ('K33', 6, K33, 0, 3),
        ('W4', 5, W4, 4, 5),
        ('P5', 5, P5, 0, 1),
        ('dumbbell', 6, DUMBBELL, 2, 3),
        ('K14', 5, K14, 0, 1),
    ]
    ok = 0
    for nm, n, E, ie, jf in tests:
        good, D = factor_check(n, E, ie, jf)
        ok += good
        print(nm, 'identity', good, 'monomials', len(D), 'neg', sum(1 for v in D.values() if v < 0))
    rng = random.Random(2034)
    for trial in range(14):
        n = rng.randint(4, 8)
        allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
        rng.shuffle(allE)
        m = rng.randint(n, min(len(allE), n + 4))
        E = allE[:m]
        adj = defaultdict(list)
        for i, (a, b) in enumerate(E):
            adj[a].append((i, b))
            adj[b].append((i, a))
        # pick a pair sharing exactly one vertex: two distinct edges at some vertex
        vs = [v for v in range(n) if len(adj[v]) >= 2]
        if not vs:
            continue
        v = rng.choice(vs)
        (i1, a1), (i2, a2) = rng.sample(adj[v], 2)
        if a1 == a2:
            continue
        good, D = factor_check(n, E, i1, i2)
        ok += good
        if not good:
            print('FACTOR FAIL', n, E, i1, i2)
    print('factor pass', ok)

    print('--- B. matroid scope ---')
    # U_{2,4} and U_{3,5} and U_{3,6}: all subsets of size <= r independent
    def uniform_rfun(r, n):
        return lambda S: min(len(S), r)
    for (r, n) in [(2, 4), (3, 5), (3, 6), (2, 5), (4, 6)]:
        rf = uniform_rfun(r, n)
        E = list(range(n))
        for (ie, jf) in itertools.combinations(E, 2):
            D, _ = matroid_delta(rf, E, ie, jf)
            neg = {k: v for k, v in D.items() if v < 0}
            if neg:
                print('U_%d,%d pair %d,%d : NEG %d of %d' % (r, n, ie, jf, len(neg), len(D)), list(neg.items())[:4])
                break
        else:
            print('U_%d,%d : all pairs nonneg' % (r, n))

    # Fano F7 over GF(2): 7 nonzero vectors of GF(2)^3
    fano = [1, 2, 3, 4, 5, 6, 7]  # 1..7 as 3-bit vectors
    rf7 = make_rfun_binary(fano)
    E7 = list(range(7))
    fails = 0
    for (ie, jf) in itertools.combinations(E7, 2):
        D, _ = matroid_delta(rf7, E7, ie, jf)
        neg = {k: v for k, v in D.items() if v < 0}
        if neg:
            fails += 1
            if fails <= 2:
                print('F7 pair', ie, jf, 'NEG', len(neg), list(neg.items())[:3])
    print('F7: pairs with negative coeff %d / 21' % fails)

    # F7*: S independent in dual iff complement spans (rank 3)
    def rf7star(S):
        comp = [x for x in E7 if x not in S]
        return len(S) if S else 0  # placeholder, replaced below
    def rf7star(S):
        S = set(S)
        comp = [x for x in E7 if x not in S]
        return len(S) + rf7(comp) - 3
    fails = 0
    for (ie, jf) in itertools.combinations(E7, 2):
        D, _ = matroid_delta(rf7star, E7, ie, jf)
        neg = {k: v for k, v in D.items() if v < 0}
        if neg:
            fails += 1
            if fails <= 2:
                print('F7* pair', ie, jf, 'NEG', len(neg), list(neg.items())[:3])
    print('F7*: pairs with negative coeff %d / 21' % fails)

    # K4 cycle matroid over GF(2) (sanity: graphic)
    colsK4 = [(1 << a) | (1 << b) for (a, b) in K4]
    rfK4 = make_rfun_binary(colsK4)
    EK4 = list(range(6))
    fails = 0
    for (ie, jf) in itertools.combinations(EK4, 2):
        D, _ = matroid_delta(rfK4, EK4, ie, jf)
        if any(v < 0 for v in D.values()):
            fails += 1
    print('K4 cycle matroid: pairs with negative coeff %d / 15' % fails)

    # random binary matroids 3x6, 4x7, 4x8: count failing pairs
    for (nv, nc, seedbase) in [(3, 6, 100), (4, 7, 200), (4, 8, 300), (5, 9, 400)]:
        tot = 0
        bad = 0
        for s in range(8):
            cols = gf2_columns(nv, nc, seedbase + s)
            rf = make_rfun_binary(cols)
            E = list(range(nc))
            for (ie, jf) in itertools.combinations(E, 2):
                D, _ = matroid_delta(rf, E, ie, jf)
                tot += 1
                if any(v < 0 for v in D.values()):
                    bad += 1
        print('random GF(2) %dx%d : failing pairs %d / %d' % (nv, nc, bad, tot))

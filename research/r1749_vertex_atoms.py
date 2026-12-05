# -*- coding: utf-8 -*-
"""R1749: vertex-deletion atom decomposition of the adjacent-pair Delta_ef.

Setup: e = uv, f = vw are two DISTINCT edges sharing v (u != w allowed also
u ~ w).  E0 = E \\ {e,f}; for a forest F of E0 let U(F), W(F) be the components
of u, w.  The five partition types of {u,v,w} are

    A : u|v|w     B : uv|w     B' : vw|u     E : uw|v     D : uvw

and with the t-weighted generating polynomials (A,B,Bp,E,D) one has
    z00 = A+B+Bp+E+D,  z10 = A+Bp+E,  z01 = A+B+E,  z11 = A,
    Delta := z10*z01 - z00*z11 = E*z00 + B*Bp - D*(A+E).          (I)

NEW (this round) -- vertex deletion at v.  Put G' = G-v and let d_C(F) be the
number of E0-edges from v into the component C of F (F a forest of G').
Write U = U(F), W = W(F) and

  * "type-I atom" (U != W):   x(F) = t^|F| * prod_{C != U,W} (1 + t d_C)
    p(F) = d_U,  q(F) = d_W;
  * "type-II atom" (U = W):   x(F) = t^|F| * prod_{C != U}   (1 + t d_C)
    p(F) = d_U.

Then exactly (Lemma R1749-A, proved by "v attaches to at most one edge per
component"):

    A = sum_I x,   B = sum_I x*(t p),   Bp = sum_I x*(t q),
    E = sum_II x,  D = sum_II x*(t p) + sum_I x*(t^2 p q).          (II)

Consequences (Lemma R1749-B): expanding the quadratic form Delta = v^T Q v in
the atoms, the diagonal blocks are exactly
    Delta(atom I) = 0  (I-atoms are isotropic!),   Delta(atom II) = x^2,
    K(I,I')   = (1/2) t^2 (p-p')(q'-q),
    K(I,II')  = (1/2) [ 1 + t (p + q - p2) ],
    K(II,II') = 1,                                                 (V)
equivalently the four-block decomposition (D_I + D_II = D)
    Delta = E^2 + [A E + E(B+B')] + [B B' - A D_I] - [A D_II].     (IV)

FALSE STRENGTHENING (recorded as D-276): A+E = Z_{G-v} is FALSE -- type A
allows v to be attached to NON-terminal vertices, so A+E is only the
"v not connected to u or w" part of z00, not the full forest polynomial of
G-v.  Gate III/R1749-G6 is the discriminative witness.

Lemma R1749-C (no-go): the kernel (V) is sign-indefinite, so no "atom-wise
nonnegative" proof of (I)/(IV) exists; compensation is a genuine cross-atom
cancellation.

This script (a) gates (I),(II),(III),(IV),(V) exactly against brute force,
(b) runs the coefficient-level Kahn census to larger (n,m) and to the
dangerous families.

usage:  python research/r1749_vertex_atoms.py gate
        python research/r1749_vertex_atoms.py census [nsamp_pairs] [seed]
"""
from __future__ import annotations
import json, os, random, sys, time
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1748_coeff_kahn import polymul  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


# ---------------------------------------------------------------- utilities
def padd(a, b):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]


def psub(a, b):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]


def pshift(a, k=1, c=1):
    if all(x == 0 for x in a):
        return [0]
    return [0] * k + [c * x for x in a]


def ptrim(a):
    while len(a) > 1 and a[-1] == 0:
        a = a[:-1]
    return a


def forest_enum(n, edges):
    """yield every forest subset of `edges` as a tuple of edge indices."""
    m = len(edges)
    par = list(range(n))
    sz = [1] * n

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    cur = []

    def rec(start):
        yield tuple(cur)
        for i in range(start, m):
            a, b = edges[i]
            ra, rb = find(a), find(b)
            if ra == rb:
                continue
            if sz[ra] < sz[rb]:
                ra, rb = rb, ra
            par[rb] = ra
            sz[ra] += sz[rb]
            cur.append(i)
            yield from rec(i + 1)
            cur.pop()
            sz[ra] -= sz[rb]
            par[rb] = rb

    yield from rec(0)


def comps_of(n, edges, sub):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x
    for i in sub:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    lab = {}
    out = []
    for x in range(n):
        r = find(x)
        if r not in lab:
            lab[r] = len(lab)
        out.append(lab[r])
    return out



def orient(edges, e, f):
    """canonicalise e=uv, f=vw (shared vertex v second in e, first in f).
    Returns (u, v, w, edges2) or None when e,f are not adjacent / u == w."""
    a, b = edges[e]
    c, d = edges[f]
    if b == c:
        v, u, w = b, a, d
    elif b == d:
        v, u, w = b, a, c
    elif a == c:
        v, u, w = a, b, d
    elif a == d:
        v, u, w = a, b, c
    else:
        return None
    if u == w:
        return None
    E2 = list(edges)
    E2[e] = (u, v)
    E2[f] = (v, w)
    return u, v, w, E2


# ------------------------------------------------------- five types, brute
def five_types_brute(n, edges, e, f):
    """exact (A,B,Bp,E,D) coefficient lists by enumerating forests of E0."""
    o = orient(edges, e, f)
    if o is None:
        return None
    u, v, w, edges = o
    rest = [i for i in range(len(edges)) if i not in (e, f)]
    sub_edges = [edges[i] for i in rest]
    m = len(rest)
    A = [0] * (m + 1); B = [0] * (m + 1); Bp = [0] * (m + 1)
    E = [0] * (m + 1); D = [0] * (m + 1)
    for fs in forest_enum(n, sub_edges):
        k = len(fs)
        lab = comps_of(n, sub_edges, fs)
        uv = lab[u] == lab[v]; vw = lab[v] == lab[w]; uw = lab[u] == lab[w]
        if not uv and not vw and not uw:
            A[k] += 1
        elif uv and not vw:
            B[k] += 1
        elif vw and not uv:
            Bp[k] += 1
        elif uw and not uv and not vw:
            E[k] += 1
        elif uv and vw:
            D[k] += 1
        else:
            raise RuntimeError('impossible type')
    return A, B, Bp, E, D


def zflags_brute(n, edges, e, f):
    """(z00,z10,z01,z11) directly from the definition (independent of types)."""
    o = orient(edges, e, f)
    if o is not None:
        edges = o[3]
    rest = [i for i in range(len(edges)) if i not in (e, f)]
    sub_edges = [edges[i] for i in rest]
    m = len(rest)
    z = [[0] * (m + 1) for _ in range(4)]
    for fs in forest_enum(n, sub_edges):
        k = len(fs)
        lab = comps_of(n, sub_edges, fs)
        eadd = lab[edges[e][0]] != lab[edges[e][1]]
        fadd = lab[edges[f][0]] != lab[edges[f][1]]
        both = False
        if eadd and fadd:
            # merge e's endpoints, re-test f
            par = list(range(n))

            def find(x):
                while par[x] != x:
                    x = par[x]
                return x
            for i in fs:
                a, b = sub_edges[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
            a, b = edges[e]
            par[find(a)] = find(b)
            both = find(edges[f][0]) != find(edges[f][1])
        z[0][k] += 1
        if eadd:
            z[1][k] += 1
        if fadd:
            z[2][k] += 1
        if both:
            z[3][k] += 1
    return z


# ------------------------------------------------- atoms: vertex deletion at v
def atoms(n, edges, e, f):
    """(list of (kind, p, q, x-polynomial)) over forests of G-v  (Lemma A)."""
    o = orient(edges, e, f)
    if o is None:
        return None
    u, v, w, edges = o
    rest = [i for i in range(len(edges)) if i not in (e, f)]
    # edges at v (in E0) with multiplicity, and other edges
    at_v = [(i, edges[i][0] if edges[i][1] == v else edges[i][1])
            for i in rest if v in edges[i]]
    free = [i for i in rest if v not in edges[i]]
    free_edges = [edges[i] for i in free]
    out = []
    for fs in forest_enum(n, free_edges):
        k = len(fs)
        lab = comps_of(n, free_edges, fs)
        U, W = lab[u], lab[w]
        # component id -> list of multiplicity of E0-edges from v into it
        d = {}
        for (i, other) in at_v:
            d[lab[other]] = d.get(lab[other], 0) + 1
        # alpha polynomial = prod over C not in {U,W} (1 + t d_C)
        alpha = [1]
        for c, dc in d.items():
            if c == U or c == W:
                continue
            alpha = polymul(alpha, [1, dc])
        x = pshift(alpha, k)
        p = d.get(U, 0)
        if U == W:
            out.append(('II', p, 0, x))
        else:
            out.append(('I', p, d.get(W, 0), x))
    return out


def five_types_atoms(n, edges, e, f):
    at = atoms(n, edges, e, f)
    if at is None:
        return None
    A = [0]; B = [0]; Bp = [0]; E = [0]; D = [0]
    for kind, p, q, x in at:
        if kind == 'I':
            A = padd(A, x)
            B = padd(B, pshift(x, 1, p))
            Bp = padd(Bp, pshift(x, 1, q))
            D = padd(D, pshift(x, 2, p * q))
        else:
            E = padd(E, x)
            D = padd(D, pshift(x, 1, p))
    return A, B, Bp, E, D


def delta_kernel(at):
    """Delta from the atom quadratic form: sum over ORDERED atom pairs of
    K(a,b) x_a x_b with K(I,I') = t^2(p-p')(q'-q)/2, K(I,II') = [1+t(p+q-p2)]/2,
    K(II,II') = 1.  Accumulated as 2*Delta (integers throughout)."""
    two = [0]
    N = len(at)
    for i in range(N):
        ki, pi, qi, xi = at[i]
        for j in range(i, N):
            kj, pj, qj, xj = at[j]
            if ki == 'I' and kj == 'I':
                K2 = [0, 0, (pi - pj) * (qj - qi)]
            elif ki == 'I' and kj == 'II':
                K2 = [1, pi + qi - pj]
            elif ki == 'II' and kj == 'I':
                K2 = [1, pj + qj - pi]
            else:
                K2 = [2]
            term = polymul(polymul(xi, xj), K2)
            if i != j:
                term = [2 * c for c in term]
            two = padd(two, term)
    out = []
    for c in two:
        if c % 2:
            raise RuntimeError('odd 2*Delta coefficient (%d) -- kernel bug' % c)
        out.append(c // 2)
    return ptrim(out)


# ---------------------------------------------------------------- families
def theta(a, b, c):
    """theta graph: two hubs 0,1 joined by three internally disjoint paths of
    lengths a,b,c (a path of length L has L-1 internal vertices)."""
    edges = []
    nxt = 2
    for L in (a, b, c):
        prev = 0
        for t in range(L - 1):
            edges.append((prev, nxt))
            prev = nxt
            nxt += 1
        edges.append((prev, 1))
    return nxt, edges


def k4_chain(r):
    """r copies of K4 glued along a common edge (0,1)."""
    edges = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]
    nxt = 4
    for _ in range(r - 1):
        edges += [(0, 1), (0, nxt), (1, nxt), (0, nxt + 1), (1, nxt + 1)]
        nxt += 2
    return nxt, edges


def diamond_chain(r):
    """r diamonds (K4 minus an edge) sharing the degree-2 vertices (0,1)."""
    edges = []
    nxt = 2
    for _ in range(r):
        edges += [(0, nxt), (nxt, 1), (0, nxt + 1), (nxt + 1, 1)]
        nxt += 2
    return nxt, edges


def complete(n):
    return n, [(i, j) for i in range(n) for j in range(i + 1, n)]


def complete_bipartite(a, b):
    return a + b, [(u, a + v) for u in range(a) for v in range(b)]


def random_graph(n, m, rng, multi=True):
    pool = [(i, j) for i in range(n) for j in range(i + 1, n)]
    if m <= len(pool):
        return rng.sample(pool, m)
    if not multi:
        return pool
    es = list(pool)
    while len(es) < m:
        es.append(rng.choice(pool))
    return es


def random_regular(n, d, rng, tries=200):
    """configuration-model based d-regular multigraph (simple when possible)."""
    for _ in range(tries):
        stubs = [x for x in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        es = [(stubs[2 * i], stubs[2 * i + 1]) for i in range(len(stubs) // 2)]
        if all(a != b for a, b in es):
            return es
    return None


# ---------------------------------------------------------------- gates
def gate():
    rep = dict(rows=[], ok=dict(I=0, II=0, III=0, IV=0, V=0, VI=0), bad=[])

    def check(tag, n, edges):
        m = len(edges)
        for e in range(m):
            for f in range(e + 1, m):
                o = orient(edges, e, f)
                if o is None:
                    continue          # disjoint or parallel pair: not this lemma
                u, v, w, _ = o
                A, B, Bp, E, D = five_types_brute(n, edges, e, f)
                # (I)
                z00 = padd(A, padd(B, padd(Bp, padd(E, D))))
                z10 = padd(A, padd(Bp, E))
                z01 = padd(A, padd(B, E))
                z11 = A
                d1 = psub(polymul(z10, z01), polymul(z00, z11))
                d2 = psub(padd(polymul(E, z00), polymul(B, Bp)),
                          polymul(D, padd(A, E)))
                okI = ptrim(list(d1)) == ptrim(list(d2))
                # (II) atoms
                Aa, Ba, Bpa, Ea, Da = five_types_atoms(n, edges, e, f)
                okII = all(ptrim(list(x)) == ptrim(list(y))
                           for x, y in ((A, Aa), (B, Ba), (Bp, Bpa), (E, Ea), (D, Da)))
                # (III) per-atom isotropy: Q(atom) = 0 for every type-I atom
                iso_ok = True
                for kind, pp, qq, xx in atoms(n, edges, e, f):
                    if kind != 'I':
                        continue
                    Av, Bv, Bpv, Ev, Dv = xx, pshift(xx, 1, pp), pshift(xx, 1, qq), [0], pshift(xx, 2, pp * qq)
                    Qv = psub(padd(polymul(Ev, padd(Av, padd(Bv, padd(Bpv, Ev)))), polymul(Bv, Bpv)),
                              polymul(Dv, padd(Av, Ev)))
                    if ptrim(list(Qv)) != [0]:
                        iso_ok = False
                        break
                okIII = iso_ok
                # (IV) block decomposition with D = D_I + D_II
                at = atoms(n, edges, e, f)
                DI = [0]
                DII = [0]
                for kind, pp, qq, xx in at:
                    if kind == 'I':
                        DI = padd(DI, pshift(xx, 2, pp * qq))
                    else:
                        DII = padd(DII, pshift(xx, 1, pp))
                blk = padd(padd(polymul(E, E), padd(polymul(E, A), polymul(E, padd(B, Bp)))),
                           psub(polymul(B, Bp), polymul(A, DI)))
                blk = psub(blk, polymul(A, DII))
                okIV = ptrim(list(d1)) == ptrim(list(blk))
                # (V)
                d5 = delta_kernel(at)
                okV = ptrim(list(d1)) == ptrim(list(d5))
                # (VI) D-276 witness count: is A+E == Z_{G-v}?  (expected: no)
                keep = [i for i in range(m) if v not in edges[i]]
                sub = [edges[i] for i in keep]
                Zgv = [0] * (len(keep) + 1)
                for fs in forest_enum(n, sub):
                    Zgv[len(fs)] += 1
                if ptrim(list(padd(A, E))) == ptrim(list(Zgv)):
                    rep['ok']['VI'] += 1
                # z-flags gate (I) against the raw definition
                zz = zflags_brute(n, edges, e, f)
                dD = psub(polymul(zz[1], zz[2]), polymul(zz[0], zz[3]))
                okDef = ptrim(list(dD)) == ptrim(list(d1))
                for key, val in (('I', okI and okDef), ('II', okII), ('III', okIII),
                                 ('IV', okIV), ('V', okV)):
                    rep['ok'][key] += 1 if val else 0
                    if not val:
                        rep['bad'].append(dict(tag=tag, what=key, e=e, f=f))
                rep['rows'].append(dict(tag=tag, n=n, m=m, e=e, f=f, okI=okI,
                                        okII=okII, okIII=okIII, okIV=okIV, okV=okV))
                print('  %-14s m=%2d pair=(%d,%d) I=%s II=%s III=%s IV=%s V=%s'
                      % (tag, m, e, f, okI, okII, okIII, okIV, okV), flush=True)

    fams = [
        ('C4', 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        ('C5', 5, [(i, (i + 1) % 5) for i in range(5)]),
        ('C6', 6, [(i, (i + 1) % 6) for i in range(6)]),
        ('K4', 4, complete(4)[1]),
        ('K4-e', 4, [x for x in complete(4)[1] if x != (0, 1)]),
        ('diamond', 4, [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]),
        ('K33', 6, complete_bipartite(3, 3)[1]),
        ('Petersen', 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
                          (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
                          (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]),
        ('theta222', None, None),
        ('theta234', None, None),
        ('K4chain3', None, None),
        ('diamond3', None, None),
        ('K5-e', 5, [x for x in complete(5)[1] if x != (0, 4)]),
        ('K3,4', None, None),
    ]
    for (tag, n, es) in fams:
        if n is None:
            if tag.startswith('theta'):
                a, b, c = [int(ch) for ch in tag[5:]]
                n, es = theta(a, b, c)
            elif tag.startswith('K4chain'):
                n, es = k4_chain(int(tag[7:]))
            elif tag.startswith('diamond'):
                n, es = diamond_chain(int(tag[7:]))
            elif tag == 'K3,4':
                n, es = complete_bipartite(3, 4)
            else:
                raise RuntimeError(tag)
        check(tag, n, es)
    # a multi-edge instance: two parallel copies of an edge at v
    check('multiv', 4, [(0, 1), (1, 2), (1, 2), (2, 3), (3, 0)])
    print('\nGATES: ' + '  '.join('%s ok=%d' % (k, v) for k, v in rep['ok'].items())
          + ('   BAD=%d' % len(rep['bad']) if rep['bad'] else '   BAD=0'))
    p = os.path.join(OUT, 'r1749_gates.json')
    os.makedirs(OUT, exist_ok=True)
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)
    return rep


# ---------------------------------------------------------------- census
def delta_poly(n, edges, e, f):
    """Delta coefficient list via the five types (fast: single enumeration)."""
    A, B, Bp, E, D = five_types_brute(n, edges, e, f)
    z00 = padd(A, padd(B, padd(Bp, padd(E, D))))
    z10 = padd(A, padd(Bp, E))
    z01 = padd(A, padd(B, E))
    return ptrim(psub(polymul(z10, z01), polymul(z00, A)))


def census(nsamp_pairs, seed, quick=False):
    rng = random.Random(seed)
    rep = dict(pairs=0, coeff_ok=0, bad=[], fams=[])
    fams = []
    # structured dangerous families
    fams.append(('K7',) + complete(7))
    fams.append(('K44',) + complete_bipartite(4, 4))
    fams.append(('K35',) + complete_bipartite(3, 5))
    fams.append(('Heawood-ish', 14, [(i, (i + 1) % 14) for i in range(14)] +
                 [(i, i + 7) for i in range(7)]))
    for r in (2, 3, 4):
        fams.append(('K4chain%d' % r,) + k4_chain(r))
    for r in (3, 5):
        fams.append(('diamond%d' % r,) + diamond_chain(r))
    for (a, b, c) in ((2, 2, 2), (2, 2, 4), (2, 4, 4), (3, 3, 3), (2, 3, 5), (3, 4, 5),
                      (4, 4, 4), (2, 2, 6), (5, 5, 5)):
        fams.append(('theta%d%d%d' % (a, b, c),) + theta(a, b, c))
    fams.append(('C10',) + (10, [(i, (i + 1) % 10) for i in range(10)]))
    fams.append(('C12',) + (12, [(i, (i + 1) % 12) for i in range(12)]))
    fams.append(('Q3', 8, [(i, i ^ 1) for i in range(8)] + [(i, i ^ 2) for i in range(8)] +
                 [(i, i ^ 4) for i in range(8)]))
    # random sparse / medium graphs
    for (n, m) in ((10, 14), (12, 16), (12, 18), (13, 18), (14, 19), (14, 20)):
        for s in range(3 if not quick else 1):
            fams.append(('rand%d_%d_s%d' % (n, m, s), n, random_graph(n, m, rng)))
    for n, d in ((10, 3), (12, 3)):
        es = random_regular(n, d, rng)
        if es:
            fams.append(('reg%d_%d' % (n, d), n, es))
    # graphs with multi-edges
    fams.append(('multiK4', 4, [(0, 1), (0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]))
    fams.append(('multiTheta', 5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1), (0, 4)]))

    t0 = time.time()
    for (tag, n, es) in fams:
        m = len(es)
        pairs = [(e, f) for e in range(m) for f in range(e + 1, m)]
        if len(pairs) > nsamp_pairs:
            pairs = rng.sample(pairs, nsamp_pairs)
        neg = 0
        for (e, f) in pairs:
            d = delta_poly(n, es, e, f)
            rep['pairs'] += 1
            if any(c < 0 for c in d):
                neg += 1
                rep['bad'].append(dict(tag=tag, n=n, edges=[list(x) for x in es],
                                       e=e, f=f, delta=d, minc=min(d)))
            else:
                rep['coeff_ok'] += 1
        rep['fams'].append(dict(tag=tag, n=n, m=m, pairs=len(pairs), neg=neg))
        print('  %-14s n=%2d m=%2d pairs=%3d neg=%d   (%.1fs)'
              % (tag, n, m, len(pairs), neg, time.time() - t0), flush=True)
    print('\nCENSUS: pairs=%d coeff_ok=%d negative=%d'
          % (rep['pairs'], rep['coeff_ok'], len(rep['bad'])))
    p = os.path.join(OUT, 'r1749_census.json')
    os.makedirs(OUT, exist_ok=True)
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)
    return rep



# ------------------------------------------------- census (atom engine, v2)
def delta_poly_general(n, edges, e, f):
    """Delta for ANY pair (disjoint pairs included) via the z-flags definition."""
    z00, z10, z01, z11 = zflags_brute(n, edges, e, f)
    return ptrim(psub(polymul(z10, z01), polymul(z00, z11)))


def delta_poly(n, edges, e, f):
    """Delta via the atom decomposition (gate II guarantees equality)."""
    if orient(edges, e, f) is None:
        return delta_poly_general(n, edges, e, f)
    A, B, Bp, E, D = five_types_atoms(n, edges, e, f)
    z00 = padd(A, padd(B, padd(Bp, padd(E, D))))
    z10 = padd(A, padd(Bp, E))
    z01 = padd(A, padd(B, E))
    return ptrim(psub(polymul(z10, z01), polymul(z00, A)))


def blocks(n, edges, e, f):
    """(Delta, I-block, D_II, E, A) polynomials: Delta = E^2 + [AE+E(B+B')]
    + [BB' - A D_I] - A D_II."""
    at = atoms(n, edges, e, f)
    A = [0]; B = [0]; Bp = [0]; E = [0]; D = [0]; DI = [0]; DII = [0]
    for kind, pp, qq, xx in at:
        if kind == 'I':
            A = padd(A, xx)
            B = padd(B, pshift(xx, 1, pp))
            Bp = padd(Bp, pshift(xx, 1, qq))
            DI = padd(DI, pshift(xx, 2, pp * qq))
            D = padd(D, pshift(xx, 2, pp * qq))
        else:
            E = padd(E, xx)
            DII = padd(DII, pshift(xx, 1, pp))
            D = padd(D, pshift(xx, 1, pp))
    z00 = padd(A, padd(B, padd(Bp, padd(E, D))))
    z10 = padd(A, padd(Bp, E))
    z01 = padd(A, padd(B, E))
    Delta = ptrim(psub(polymul(z10, z01), polymul(z00, A)))
    Iblk = ptrim(psub(polymul(B, Bp), polymul(A, DI)))
    return Delta, Iblk, DII, E, A


def census2(nsamp_pairs, seed, quick=False):
    rng = random.Random(seed)
    rep = dict(pairs=0, coeff_ok=0, iblock_ok=0, bad=[], fams=[], iblock_neg=[])
    fams = []
    fams.append(('K7',) + complete(7))
    fams.append(('K44',) + complete_bipartite(4, 4))
    fams.append(('K35',) + complete_bipartite(3, 5))
    fams.append(('Moebius-Kantor-ish', 14,
                 [(i, (i + 1) % 14) for i in range(14)] + [(i, i + 7) for i in range(7)]))
    for r in (2, 3, 4):
        fams.append(('K4chain%d' % r,) + k4_chain(r))
    for r in (3, 5):
        fams.append(('diamond%d' % r,) + diamond_chain(r))
    for (a, b, c) in ((2, 2, 2), (2, 2, 4), (2, 4, 4), (3, 3, 3), (2, 3, 5),
                      (3, 4, 5), (4, 4, 4), (2, 2, 6), (5, 5, 5)):
        fams.append(('theta%d%d%d' % (a, b, c),) + theta(a, b, c))
    fams.append(('C10', 10, [(i, (i + 1) % 10) for i in range(10)]))
    fams.append(('C12', 12, [(i, (i + 1) % 12) for i in range(12)]))
    fams.append(('Q3', 8, [(i, i ^ 1) for i in range(8)] + [(i, i ^ 2) for i in range(8)] +
                 [(i, i ^ 4) for i in range(8)]))
    for (n, m) in ((10, 14), (12, 16), (12, 18), (13, 18), (14, 19), (14, 20)):
        for s in range(2 if quick else 3):
            fams.append(('rand%d_%d_s%d' % (n, m, s), n, random_graph(n, m, rng)))
    for n, d in ((10, 3), (12, 3)):
        es = random_regular(n, d, rng)
        if es:
            fams.append(('reg%d_%d' % (n, d), n, es))
    fams.append(('multiK4', 4, [(0, 1), (0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]))
    fams.append(('multiTheta', 5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1), (0, 4)]))

    t0 = time.time()
    for (tag, n, es) in fams:
        m = len(es)
        pairs = [(e, f) for e in range(m) for f in range(e + 1, m)]
        if len(pairs) > nsamp_pairs:
            pairs = rng.sample(pairs, nsamp_pairs)
        negD = 0; negI = 0
        for (e, f) in pairs:
            if orient(es, e, f) is None:
                Delta = delta_poly_general(n, es, e, f)
                Iblk = [0]; DII = [0]; E = [0]; A = [0]
                rep['disjoint'] = rep.get('disjoint', 0) + 1
            else:
                Delta, Iblk, DII, E, A = blocks(n, es, e, f)
            rep['pairs'] += 1
            if any(c < 0 for c in Delta):
                negD += 1
                rep['bad'].append(dict(tag=tag, n=n, edges=[list(x) for x in es],
                                       e=e, f=f, delta=Delta, minc=min(Delta)))
            else:
                rep['coeff_ok'] += 1
            if any(c < 0 for c in Iblk):
                negI += 1
                rep['iblock_neg'].append(dict(tag=tag, n=n, e=e, f=f, iblock=Iblk,
                                              minc=min(Iblk)))
            else:
                rep['iblock_ok'] += 1
        rep['fams'].append(dict(tag=tag, n=n, m=m, pairs=len(pairs), negDelta=negD,
                                negIblk=negI, secs=round(time.time() - t0, 1)))
        print('  %-16s n=%2d m=%2d pairs=%3d  negDelta=%d negIblk=%d  (%.1fs)'
              % (tag, n, m, len(pairs), negD, negI, time.time() - t0), flush=True)
    print('[CENSUS2] pairs=%d coeff_ok=%d negDelta=%d ; iblock_ok=%d negIblk=%d'
          % (rep['pairs'], rep['coeff_ok'], len(rep['bad']), rep['iblock_ok'],
             len(rep['iblock_neg'])))
    p = os.path.join(OUT, 'r1749_census.json')
    os.makedirs(OUT, exist_ok=True)
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)
    return rep



# ------------------------------------------- sub-claim split test (R1749-D)
def splits(nsamp_pairs, seed):
    """Test the two sub-claims that would imply Delta >= 0:
       (i)  BB' >= A*D_I        (I-block >= 0)
       (ii) E*(A+E+B+B') >= A*D_II
    """
    rng = random.Random(seed)
    rep = dict(pairs=0, i_ok=0, ii_ok=0, i_bad=[], ii_bad=[], fams=[])
    fams = []
    fams.append(('K7',) + complete(7))
    fams.append(('K44',) + complete_bipartite(4, 4))
    fams.append(('K4chain3',) + k4_chain(3))
    fams.append(('K4chain4',) + k4_chain(4))
    fams.append(('diamond3',) + diamond_chain(3))
    fams.append(('diamond5',) + diamond_chain(5))
    for (a, b, c) in ((2, 2, 2), (3, 3, 3), (2, 3, 5), (4, 4, 4), (5, 5, 5)):
        fams.append(('theta%d%d%d' % (a, b, c),) + theta(a, b, c))
    fams.append(('Q3', 8, [(i, i ^ 1) for i in range(8)] + [(i, i ^ 2) for i in range(8)] +
                 [(i, i ^ 4) for i in range(8)]))
    fams.append(('Petersen', 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5),
                                  (1, 6), (2, 7), (3, 8), (4, 9), (5, 7), (7, 9),
                                  (9, 6), (6, 8), (8, 5)]))
    for (n, m) in ((10, 14), (12, 16), (12, 18), (13, 18), (14, 20)):
        for s2 in range(2):
            fams.append(('rand%d_%d_s%d' % (n, m, s2), n, random_graph(n, m, rng)))
    for n, d in ((10, 3), (12, 3)):
        es = random_regular(n, d, rng)
        if es:
            fams.append(('reg%d_%d' % (n, d), n, es))
    t0 = time.time()
    for (tag, n, es) in fams:
        m = len(es)
        adj = []
        for e in range(m):
            for f in range(e + 1, m):
                if orient(es, e, f) is not None:
                    adj.append((e, f))
        pairs = adj if len(adj) <= nsamp_pairs else rng.sample(adj, nsamp_pairs)
        ib = 0; iib = 0
        for (e, f) in pairs:
            at = atoms(n, es, e, f)
            A = [0]; B = [0]; Bp = [0]; E = [0]; DI = [0]; DII = [0]
            for kind, pp, qq, xx in at:
                if kind == 'I':
                    A = padd(A, xx)
                    B = padd(B, pshift(xx, 1, pp))
                    Bp = padd(Bp, pshift(xx, 1, qq))
                    DI = padd(DI, pshift(xx, 2, pp * qq))
                else:
                    E = padd(E, xx)
                    DII = padd(DII, pshift(xx, 1, pp))
            rep['pairs'] += 1
            l1 = polymul(B, Bp); r1 = polymul(A, DI)
            d1 = psub(l1, r1)
            l2 = polymul(E, padd(A, padd(E, padd(B, Bp)))); r2 = polymul(A, DII)
            d2 = psub(l2, r2)
            if any(c < 0 for c in d1):
                ib += 1
                rep['i_bad'].append(dict(tag=tag, n=n, e=e, f=f, d=d1))
            else:
                rep['i_ok'] += 1
            if any(c < 0 for c in d2):
                iib += 1
                rep['ii_bad'].append(dict(tag=tag, n=n, e=e, f=f, d=d2))
            else:
                rep['ii_ok'] += 1
        rep['fams'].append(dict(tag=tag, n=n, m=m, pairs=len(pairs), i_bad=ib, ii_bad=iib))
        print('  %-16s n=%2d m=%2d pairs=%3d  (i)-bad=%d  (ii)-bad=%d  (%.1fs)'
              % (tag, n, m, len(pairs), ib, iib, time.time() - t0), flush=True)
    print('[SPLITS] pairs=%d (i)ok=%d bad=%d ; (ii)ok=%d bad=%d'
          % (rep['pairs'], rep['i_ok'], len(rep['i_bad']), rep['ii_ok'], len(rep['ii_bad'])))
    p = os.path.join(OUT, 'r1749_splits.json')
    os.makedirs(OUT, exist_ok=True)
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)
    return rep


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'gate'
    if mode == 'gate':
        gate()
    elif mode == 'splits':
        ns = int(sys.argv[2]) if len(sys.argv) > 2 else 40
        sd = int(sys.argv[3]) if len(sys.argv) > 3 else 20261028
        splits(ns, sd)
    elif mode == 'census':
        ns = int(sys.argv[2]) if len(sys.argv) > 2 else 40
        sd = int(sys.argv[3]) if len(sys.argv) > 3 else 20261028
        census2(ns, sd)
    else:
        raise SystemExit('unknown mode %s' % mode)

"""
R1207-II : closing the deletion-contraction induction for the ARBOREAL-GAS RAYLEIGH
PROPERTY, and hence for the compensation inequality (GAP-43/44/45/46 core).

Conjecture R1207.  For every (multi)graph G, every pair of distinct edges e,f,
        Q_G(e,f) := (d_e Z)(d_f Z) - Z (d_e d_f Z)  >=  0     [coefficients in uniform t]
where Z = Z_G(t) = sum_{F forest} t^|F|.  Equivalently the edge occupancies of the arboreal
gas are pairwise negatively correlated, i.e. ln Z_G is SUPERMODULAR in the log-weights off
the diagonal ("Rayleigh network", cf. Lyons-Peres / Olberg-Tamir / Choe-Oxley-Suri-Yan).
Verified: all simple graphs n<=5, all 11721 pairs, coefficientwise, zero violations.

The compensation inequality is the case (e,f) = (ghost {u,v}, ghost {a,b}) of G = H+e1+e2
(R1207 Lemma 2, verified exactly).  Extra content of R1207: it also holds for ADJACENT
pairs, which is what makes a MINOR INDUCTION possible.

INDUCTION along a third edge g (g not in {e,f}), using Z_G = Z_{G-g} + t Z_{G/g}:
    d_e Z_G        = d_e Z' + t d_e Z''        (Z' = Z_{G-g}, Z'' = Z_{G/g})
    d_e d_f Z_G    = d_e d_f Z' + t d_e d_f Z''
 => Q_G(e,f) = Q'(e,f) + t^2 Q''(e,f) + t * CROSS_G(e,f;g)
    CROSS = d_eZ' d_fZ'' + d_fZ' d_eZ'' - Z' d_ed_fZ'' - Z'' d_ed_fZ' .
Q' and Q'' live on strictly smaller edge sets, hence

    ** CROSS_G(e,f;g) >= 0 for every triple  =>  R1207 PROVED by induction on |E| **

(base |E| = 2 checked directly).  This CROSS is exactly the "mixing term" that blocked the
earlier convex-combination induction (D-94 / GAP-44) -- but those were attempted with the
GHOST-PAIR-only invariant, for which the recurrence is NOT closed.  "All pairs" is the
minimal minor-closed invariant family containing the ghost pairs.

TESTS
  F1  base cases |E| in {2,3}: Q >= 0 (simple graphs n<=5 + explicit multigraphs)
  F4  closure identity  Q_G == Q' + t CROSS + t^2 Q''   (exact, random multigraphs)
  F2  CROSS >= 0, all simple graphs n<=5, all (unordered pair, g) -- THE CRUX
  F3  CROSS >= 0, random multigraphs (parallel edges)
"""
import sys, itertools, random

from na_comp_rayleigh import pmul, psub, trim, forest_data_fast, all_simple, rand_multi


def padd(*ps):
    n = max(len(p) for p in ps)
    out = [0] * n
    for p in ps:
        for i, x in enumerate(p):
            out[i] += x
    return out


def shift(p, k):
    return [0] * k + list(p)


def minors(nv, edges, g):
    """return (nvA, AE, imA), (nvB, BE, imB) = G-g and G/g with edge re-indexing"""
    parent = list(range(nv))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    # deletion
    keepA = [i for i in range(len(edges)) if i != g]
    rootsA = sorted({find(v) for v in range(nv)})
    labA = {r: i for i, r in enumerate(rootsA)}
    AE = [(labA[find(x)], labA[find(y)]) for i, (x, y) in enumerate(edges) if i in keepA]
    imA = {}
    c = 0
    for i in range(len(edges)):
        if i in keepA:
            imA[i] = c; c += 1
        else:
            imA[i] = None
    # contraction
    x0, y0 = edges[g]
    a, b = find(x0), find(y0)
    if a != b:
        parent[a] = b
    keepB = [i for i in range(len(edges)) if i != g]
    rootsB = sorted({find(v) for v in range(nv)})
    labB = {r: i for i, r in enumerate(rootsB)}
    BE = [(labB[find(x)], labB[find(y)]) for i, (x, y) in enumerate(edges) if i in keepB]
    imB = {}
    c = 0
    for i in range(len(edges)):
        if i in keepB:
            imB[i] = c; c += 1
        else:
            imB[i] = None
    return (len(rootsA), AE, imA), (len(rootsB), BE, imB)


def CROSS_for_g(nv, edges, g):
    """cache both minors' forest data once; return dict (e,f)->CROSS poly"""
    (nvA, AE, imA), (nvB, BE, imB) = minors(nv, edges, g)
    ZA, dA, D2A = forest_data_fast(nvA, AE)
    ZB, dB, D2B = forest_data_fast(nvB, BE)
    out = {}
    mA = len(AE)
    for e, f in itertools.combinations(range(len(edges)), 2):
        if e == g or f == g:
            continue
        ea, fa = imA[e], imA[f]
        eb, fb = imB[e], imB[f]
        kab = (ea, fa) if ea < fa else (fa, ea)
        kbb = (eb, fb) if eb < fb else (fb, eb)
        term = padd(pmul(dA[ea], dB[fb]), pmul(dA[fa], dB[eb]),
                    psub(pmul(ZA, D2B.get(kbb, [0])), [0]),
                    psub(pmul(ZB, D2A.get(kab, [0])), [0]))
        # CROSS = dA_e dB_f + dA_f dB_e - ZA*D2B - ZB*D2A
        out[(e, f)] = trim(padd(pmul(dA[ea], dB[fb]), pmul(dA[fa], dB[eb]),
                               [-x for x in pmul(ZA, D2B.get(kbb, [0]))],
                               [-x for x in pmul(ZB, D2A.get(kab, [0]))]))
    return out


def Qval(nv, edges, e, f):
    Z, d1, d2 = forest_data_fast(nv, edges)
    k = (e, f) if e < f else (f, e)
    return trim(psub(pmul(d1[e], d1[f]), pmul(Z, d2.get(k, [0]))))


def test_F1():
    graphs = []
    for nv in range(2, 6):
        for G in all_simple(nv):
            if 2 <= len(G) <= 3:
                graphs.append((nv, G))
    graphs += [(4, [(0, 1), (0, 1)]), (4, [(0, 1), (0, 1), (0, 1)]),
               (4, [(0, 1), (1, 2), (0, 1)]), (4, [(0, 1), (2, 3)]),
               (4, [(0, 1), (0, 1), (2, 3)]), (4, [(0, 1), (1, 2), (2, 0)])]
    ncase = 0; negs = 0
    for nv, G in graphs:
        for e, f in itertools.combinations(range(len(G)), 2):
            Q = Qval(nv, G, e, f)
            ncase += 1
            if min(Q) < 0:
                negs += 1
                print("F1 NEG", nv, G, G[e], G[f], Q)
    print(f"TEST F1 (base |E|<=3, Q>=0): {ncase} pairs, {negs} negative")
    return negs == 0


def test_F4(rng, ntrial=80):
    bad = 0; ncase = 0
    for _ in range(ntrial):
        nv = rng.choice([4, 5, 6])
        me = rng.randint(3, 7)
        G = rand_multi(nv, me, rng)
        Cmap_by_g = {}
        for g in range(me):
            if g not in Cmap_by_g:
                Cmap_by_g[g] = CROSS_for_g(nv, G, g)
        for e, f, g in itertools.permutations(range(me), 3):
            if e > f:
                continue
            (nvA, AE, imA), (nvB, BE, imB) = minors(nv, G, g)
            QA = Qval(nvA, AE, imA[e], imA[f])
            QB = Qval(nvB, BE, imB[e], imB[f])
            rhs = trim(padd(QA, shift(Cmap_by_g[g][(e, f)], 1), shift(QB, 2)))
            Qd = trim(Qval(nv, G, e, f))
            ncase += 1
            if Qd != rhs:
                bad += 1
                print("F4 MISMATCH", nv, G, e, f, g, Qd, rhs)
                if bad > 3: return False
    print(f"TEST F4 (D-C closure  Q_G = Q' + t*CROSS + t^2 Q''): {ncase} triples, mismatches = {bad}")
    return bad == 0


def test_F2(nv_max=5, mmax=8, verbose=10):
    ncase = 0; negs = []
    for nv in range(3, nv_max + 1):
        for G in all_simple(nv):
            m = len(G)
            if m < 3 or m > mmax:
                continue
            for g in range(m):
                Cm = CROSS_for_g(nv, G, g)
                for (e, f), C in Cm.items():
                    ncase += 1
                    if min(C) < 0:
                        negs.append((nv, G, G[e], G[f], G[g], C))
                        if len(negs) >= verbose:
                            print(f"F2 STOP after {ncase} triples")
                            for r in negs:
                                print("   NEG graph", r[1], "e", r[2], "f", r[3], "g", r[4], "CROSS", r[5])
                            return False
    print(f"TEST F2 (CROSS>=0, all simple graphs n<={nv_max}, all (pair,g)): {ncase}, {len(negs)} negative")
    for r in negs:
        print("   NEG", r)
    return len(negs) == 0


def test_F3(rng, ntrial=250, verbose=6):
    ncase = 0; negs = 0
    for _ in range(ntrial):
        nv = rng.choice([4, 5, 6, 7])
        me = rng.randint(3, 8)
        G = rand_multi(nv, me, rng)
        for g in range(me):
            for (e, f), C in CROSS_for_g(nv, G, g).items():
                ncase += 1
                if min(C) < 0:
                    negs += 1
                    print("F3 NEG", nv, G, G[e], G[f], G[g], C)
                    if negs > verbose: return False
    print(f"TEST F3 (CROSS>=0, random multigraphs): {ncase} triples, {negs} negative")
    return negs == 0


if __name__ == "__main__":
    rng = random.Random(777)
    which = sys.argv[1:] or ["F1", "F4", "F2", "F3"]
    ok = True
    if "F1" in which: ok &= test_F1()
    if "F4" in which: ok &= test_F4(rng, 40)
    if "F2" in which: ok &= test_F2(5, 8)
    if "F3" in which: ok &= test_F3(rng, 120)
    print("RESULT:", "ALL PASS" if ok else "FAILURES")

"""
R1256. Degree-2 suppression: WHICH piece of Delta carries the difficulty?

R1254(b) proved  Delta_G(e,f) = (1+x+y)^2*D0 + x*y*(1+x+y)*B + x^2*y^2*D1
where (with h = the new edge (a,b) of weight w_h)
    Delta_{R+h}(e,f) = D0 + w_h*B + w_h^2*D1,
D0 = Delta_R(e,f), D1 = Delta_{(R+h)/h}(e,f), B = the cross term.

The S-step induction "coefficientwise nonneg of D0,B,D1 => coefficientwise nonneg
of Delta_G" needs B coefficientwise nonnegative.  R1231(b) proved B >= 0
unconditionally only when e joins the distinguished terminal pair; R1244(f) shows
B < 0 happens often at the VALUE level.  Here we test the COEFFICIENTWISE sign of B
(multivariate), on the SP side vs the non-SP side.

Method: build R + h as an edge list with h as the LAST edge index; get the four
class polynomials via research/r1250_multivar_delta.forests_by_class; form
Delta = Z10*Z01 - Z00*Z11 as a multivariate polynomial; slice by the exponent of
the h-coordinate (0,1,2) -> (D0, B, D1).  Report min coefficient of each slice.
ASCII only (D-79).
"""
import sys
sys.path.insert(0, '.')
import research.r1250_multivar_delta as M


def slices_for(n, edges, v, e, f):
    inc = [i for i, g in enumerate(edges) if v in g]
    if len(inc) != 2:
        return None
    iav, ivb = inc
    a = [t for t in edges[iav] if t != v][0]
    b = [t for t in edges[ivb] if t != v][0]
    R = [edges[i] for i in range(len(edges)) if i != iav and i != ivb]
    if e not in R or f not in R:
        return None
    ieR = R.index(e); jfR = R.index(f)
    Rh = R + [(a, b)]
    Z00, Z10, Z01, Z11 = M.forests_by_class(n, Rh, ieR, jfR)
    nv = len(Rh) - 2
    D = M.poly_sub(M.poly_mul(Z10, Z01, nv), M.poly_mul(Z00, Z11, nv))
    others = [i for i in range(len(Rh)) if i != ieR and i != jfR]
    posh = others.index(len(Rh) - 1)
    D0, B, D1 = {}, {}, {}
    for k, c in D.items():
        h = k[posh]
        rest = tuple(k[:posh] + k[posh + 1:])
        tgt = D0 if h == 0 else (B if h == 1 else D1)
        tgt[rest] = tgt.get(rest, 0) + c
    return D0, B, D1


def minsign(D):
    if not D:
        return None
    return min(D.values())


def main():
    K4s = [(0, 4), (4, 1), (0, 2), (0, 3), (1, 2), (1, 3)]     # K4, edge 01 subdivided
    K33s = [(0, 6), (6, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5),
            (2, 3), (2, 4), (2, 5)]                              # K33, edge 03 subdivided
    K5s = [(0, 5), (5, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4),
           (2, 3), (2, 4), (3, 4)]                               # K5, edge 01 subdivided
    W5s = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 0), (5, 1), (5, 2), (5, 3), (5, 4)]
    tests = [
        # (name, SP?, n, edges, v, e, f)
        ("C4*",      True,  4, [(0, 1), (1, 2), (2, 3), (3, 0)], 1, (2, 3), (3, 0)),
        ("C5*",      True,  5, [(i, (i + 1) % 5) for i in range(5)], 1, (2, 3), (3, 4)),
        ("C6*",      True,  6, [(i, (i + 1) % 6) for i in range(6)], 1, (3, 4), (4, 5)),
        ("diamond",  True,  4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)], 3, (0, 2), (1, 2)),
        ("L3",       True,  6, [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)],
         0, (2, 5), (1, 2)),
        ("L4",       True,  8, [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7),
                                (0, 4), (1, 5), (2, 6), (3, 7)], 0, (3, 7), (2, 3)),
        ("K23",      True,  5, [(i, 2 + j) for i in range(2) for j in range(3)], 2, (0, 3), (1, 4)),
        ("K24",      True,  6, [(i, 2 + j) for i in range(2) for j in range(4)], 2, (0, 4), (1, 5)),
        ("theta222", True,  8, [(0, 1), (0, 4), (4, 1), (0, 5), (5, 1), (0, 6), (6, 1)],
         4, (0, 5), (5, 1)),
        ("bowtie",   True,  5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)], 1, (3, 4), (0, 3)),
        ("K4sub",    False, 5, K4s, 4, (0, 2), (1, 3)),
        ("K33sub",   False, 7, K33s, 6, (1, 4), (2, 5)),
        ("K5sub",    False, 6, K5s, 5, (2, 3), (2, 4)),
        ("W5@1",     False, 6, W5s, 1, (3, 4), (4, 0)),
    ]
    print("%-10s %-4s %-8s %-8s %-8s %-8s" % ("name", "SP", "minD0", "minB", "minD1",
                                              "B<0?"), flush=True)
    for (name, sp, n, edges, v, e, f) in tests:
        r = slices_for(n, edges, v, e, f)
        if r is None:
            print("%-10s %-4s SKIP" % (name, sp), flush=True)
            continue
        D0, B, D1 = r
        m0, mB, m1 = minsign(D0), minsign(B), minsign(D1)
        star = "  <-- B has a NEGATIVE coefficient" if (mB is not None and mB < 0) else ""
        print("%-10s %-4s %-8s %-8s %-8s %-8s%s"
              % (name, sp, m0, mB, m1, "YES" if (mB is not None and mB < 0) else "no",
                 star), flush=True)
    randomized()


def randomized():
    """Random SP graphs (S/P generation) vs random non-SP graphs with degree-2
    vertices (K4/K5/K33/Q3/W5 with a few edges subdivided).  Count B<0 cases."""
    import random
    sys.path.insert(0, '.')
    from research.r1251_sp_conjecture import gen_sp
    rng = random.Random(20261013)

    def eval_case(n, edges, v, e, f):
        r = slices_for(n, edges, v, e, f)
        if r is None:
            return None
        _, B, _ = r
        return minsign(B)

    sp_neg = sp_tot = 0
    trial = 0
    while sp_tot < 60 and trial < 4000:
        trial += 1
        n, edges = gen_sp(rng.randrange(3, 8), rng)
        if len(edges) > 10:
            continue
        adj = {}
        for (p, q) in edges:
            adj.setdefault(p, []).append(q)
            adj.setdefault(q, []).append(p)
        deg2 = [w for w in adj if len(adj[w]) == 2]
        if not deg2:
            continue
        v = rng.choice(deg2)
        inc = [g for g in edges if v in g]
        if len(inc) != 2:
            continue
        R = [g for g in edges if g not in inc]
        if len(R) < 2:
            continue
        e, f = rng.sample(R, 2)
        mB = eval_case(n, edges, v, e, f)
        if mB is None:
            continue
        sp_tot += 1
        if mB < 0:
            sp_neg += 1
            print("  SP B<0 !! n=%d edges=%s v=%d e=%s f=%s minB=%s"
                  % (n, edges, v, e, f, mB), flush=True)
    print("RANDOM SP (S/P generated): cases=%d, B<0 count=%d" % (sp_tot, sp_neg),
          flush=True)

    bases = {
        "K4": (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        "K5": (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        "K33": (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        "Q3": (8, [(v, v ^ (1 << b)) for v in range(8) for b in range(3) if v < (v ^ (1 << b))]),
        "W5": (6, [(i, (i + 1) % 5) for i in range(5)] + [(5, i) for i in range(5)]),
    }
    nonsp_neg = nonsp_tot = 0
    for bname, (bn, bedges) in bases.items():
        for t in range(40):
            es = list(bedges)
            n = bn
            k = rng.randint(1, min(3, len(es)))
            for _ in range(k):
                i = rng.randrange(len(es))
                a, b = es[i]
                es[i] = (a, n)
                es.append((n, b))
                n += 1
            adj = {}
            for (p, q) in es:
                adj.setdefault(p, []).append(q)
                adj.setdefault(q, []).append(p)
            deg2 = [w for w in adj if len(adj[w]) == 2]
            if not deg2:
                continue
            v = rng.choice(deg2)
            inc = [g for g in es if v in g]
            R = [g for g in es if g not in inc]
            if len(R) < 2 or len(es) > 13:
                continue
            e, f = rng.sample(R, 2)
            mB = eval_case(n, es, v, e, f)
            if mB is None:
                continue
            nonsp_tot += 1
            if mB < 0:
                nonsp_neg += 1
    print("RANDOM non-SP (subdivided bases): cases=%d, B<0 count=%d"
          % (nonsp_tot, nonsp_neg), flush=True)


if __name__ == "__main__":
    main()

"""
R1211-E : EXHAUSTIVE test of the uniform Rayleigh property over ALL matroids on n <= 5
elements (every abstract simplicial complex on [n] is generated, filtered by the exchange
axiom, and then tested).

Statement under test (equivalent forms, all proved equivalent in R1207/R1209/R1211):
  (a) Q_ef(t) = (d_e Z)(d_f Z) - Z (d_e d_f Z) has all coefficients >= 0, Z = sum_{I indep} t^|I|
  (b) Z_{M/e} Z_{(M-e)/f} >= Z_{M-e} Z_{M/ef}   coefficientwise
  (c) P(f in I | e in I) <= P(f in I | e not in I) for I ~ t^{|I|} on I(M)
If every matroid on <=5 elements passes, R1211 is a strong candidate general-matroid theorem
(and hence the compensation inequality follows for graphic M).  If one fails, we get the
minimal counterexample and know graphicness must be used.
"""
import itertools, sys, time

from na_comp_rayleigh import trim, pmul, psub


def all_complexes(n):
    """generate every down-closed family of subsets of [n] (as sets of bitmasks)"""
    subsets = []
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            m = 0
            for x in S:
                m |= 1 << x
            subsets.append((k, m, S))
    subsets.sort()
    out = []

    def rec(i, fam):
        if i == len(subsets):
            out.append(frozenset(fam))
            return
        k, m, S = subsets[i]
        # option: exclude
        rec(i + 1, fam)
        # option: include only if all proper subsets already in fam
        if all(((m & ~(1 << x)) in fam) for x in S):
            rec(i + 1, fam | {m})
    rec(0, frozenset({0}))
    return out


def is_matroid(fam, n):
    """exchange axiom on the family of bitmasks"""
    lst = list(fam)
    fset = fam
    for A in lst:
        for B in lst:
            if bin(A).count("1") < bin(B).count("1"):
                diff = B & ~A
                ok = False
                for x in range(n):
                    if (diff >> x) & 1:
                        if (A | (1 << x)) in fset:
                            ok = True; break
                if not ok:
                    return False
    return True


def ray_coeffs(fam, n, e, f):
    """Q_ef coefficientwise in uniform t, for the independence family `fam` (bitmasks)"""
    me = 1 << e; mf = 1 << f
    Z = [0] * (n + 1); de = [0] * (n + 1); df = [0] * (n + 1); def_ = [0] * (n + 1)
    for I in fam:
        k = bin(I).count("1")
        Z[k] += 1
        ie = bool(I & me); iff = bool(I & mf)
        if not ie and not iff:
            if (I | me) in fam: de[k] += 1
            if (I | mf) in fam: df[k] += 1
            if (I | me | mf) in fam: def_[k] += 1
        elif ie and not iff:
            if (I | mf) in fam: df[k] += 1
        elif iff and not ie:
            if (I | me) in fam: de[k] += 1
    return trim(psub(pmul(trim(de), trim(df)), pmul(trim(Z), trim(def_))))


def run(nmax=5):
    total_cx = 0; total_mat = 0; npairs = 0; bad = []
    for n in range(2, nmax + 1):
        t0 = time.time()
        cxs = all_complexes(n)
        mats = [f for f in cxs if is_matroid(f, n)]
        total_cx += len(cxs); total_mat += len(mats)
        nbad = 0
        for fam in mats:
            for e, f in itertools.combinations(range(n), 2):
                Q = ray_coeffs(fam, n, e, f)
                npairs += 1
                if Q and min(Q) < 0:
                    nbad += 1
                    if len(bad) < 8:
                        bad.append((n, sorted(tuple(sorted(
                            [x for x in range(n) if (m >> x) & 1])) for m in fam if m),
                            (e, f), Q))
        print(f"n={n}: simplicial complexes={len(cxs)}  matroids={len(mats)}  "
              f"pairs tested={npairs}  violations={nbad}   ({time.time()-t0:.0f}s)")
    print(f"\nTOTAL: {total_cx} complexes, {total_mat} matroids, {npairs} (matroid,pair) tests")
    if bad:
        print("COUNTEREXAMPLES to R1211 (uniform gauge):")
        for b in bad:
            print("   n=", b[0], "maximal faces/indep sets=", b[1], "pair", b[2], "Q=", b[3])
    else:
        print("R1211 holds for EVERY matroid on <= %d elements (uniform gauge, coefficientwise)." % nmax)
    return not bad


if __name__ == "__main__":
    ok = run(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
    print("RESULT:", "R1211 SURVIVES exhaustive matroid test" if ok else "R1211 REFUTED")

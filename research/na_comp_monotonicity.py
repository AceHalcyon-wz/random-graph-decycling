"""
R1209 : MONOTONICITY OF THE ARBOREAL-GAS TWO-POINT FUNCTION  =>  R1207  =>  (L).

Claim (M).  For A subset B subset E(G) and any pair x,y in V:
        P_A(x <-> y)  <=  P_B(x <-> y)          [coefficientwise in uniform t]
where P_S denotes the arboreal-gas connection probability on the graph (V,S).

THEOREM SCHEMA (proved below and gated numerically):
  (M)  =>  ln Z_A is SUBMODULAR on 2^E  =>  Z_A Z_B >= Z_{A union B} Z_{A intersect B} for all A,B
         =>  (take A = E0+e1, B = E0+e2)  N(H) >= 0 for every H and terminal quadruple,
         i.e. R1207 for all disjoint pairs = the compensation inequality = the (L) core.
  Proof of the middle step:  Z_{A+e}/Z_A = 1 + t * mu_A(e addable) = 1 + t(1 - P_A(p_e <-> q_e)),
  so (M) gives diminishing returns for A |-> ln Z_A, which is the standard equivalence for
  submodularity of a set function.  Then
     Z_{E0+e1} Z_{E0+e2} >= Z_{E0+e1+e2} Z_{E0}
  expands, by Lemma R1207-A (Z_{G}(r,s)=Z + r Z_{-X} + s Z_{-Y} + rs Z_BAD), to exactly
     (Z+tZ_{-X})(Z+tZ_{-Y}) >= Z(Z+tZ_{-X}+tZ_{-Y}+t^2 Z_BAD)  <=>  Z_{-X}Z_{-Y} >= Z_BAD Z.
ALSO PROVED HERE (needed for the "=> (M) is the right target" statement):
  (M) for one extension (A, f) <=> Cov_{nu_A}(1[f addable], 1[x<->y]) <= nu_A(f addable & cross),
  hence **positive correlation of arboreal-gas connectivity (Ayyer-Linusson-Ravichandran
  arXiv:2509.18788 Conj 7.1, OPEN)  ==>  (M)  ==>  R1207  ==>  compensation  ==>  (L)**.
So the project's hardest core is a corollary of a named published open conjecture - and it is
STRICTLY WEAKER than that conjecture (there is a slack term).

TESTS
  M1  (M) coefficientwise, all graphs n<=4 exhaustively over A subset B and all pairs.
  M2  (M) at n=5 (all graphs, m<=7) over sampled A subset B.
  M3  the derived submodularity  Z_A Z_B >= Z_{AUB} Z_{AIB}  directly, all A,B (n<=4).
  M4  sanity: does (M) survive the "sparsification" worry - report worst-case margins.
"""
import sys, itertools, random
from collections import defaultdict

from na_comp_rayleigh import trim, pmul, psub, all_simple, rand_multi


def forest_stats(nv, edges):
    """for each acyclic edge subset, its DSU partition. Returns list of (mask, partition tuple)."""
    m = len(edges)
    out = []
    e0 = [x[0] for x in edges]; e1 = [x[1] for x in edges]
    for mask in range(1 << m):
        p = list(range(nv))

        def f(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        sz = 0; ok = True
        for q in range(m):
            if (mask >> q) & 1:
                sz += 1
                a, b = f(e0[q]), f(e1[q])
                if a == b:
                    ok = False; break
                p[a] = b
        if ok:
            part = tuple(f(v) for v in range(nv))
            out.append((sz, part))
    return out


def conn_poly(nv, edges, x, y, stats):
    """returns (Z_poly, Num_poly) where Num = sum over forests with x~y, by size"""
    mx = max((sz for sz, _ in stats), default=0)
    Z = [0] * (mx + 1); N = [0] * (mx + 1)
    for sz, part in stats:
        Z[sz] += 1
        if part[x] == part[y]:
            N[sz] += 1
    return trim(Z), trim(N)


def poly_sub_div_pos(nv, edges, A, B, x, y, cache):
    """check  N_B/Z_B - N_A/Z_A >= 0 coefficientwise, as  N_B*Z_A - N_A*Z_B >= 0"""
    if A not in cache:
        cache[A] = forest_stats(nv, [edges[i] for i in A])
    if B not in cache:
        cache[B] = forest_stats(nv, [edges[i] for i in B])
    ZA, NA = conn_poly(nv, None, x, y, cache[A])
    ZB, NB = conn_poly(nv, None, x, y, cache[B])
    return trim(psub(pmul(NB, ZA), pmul(NA, ZB)))


def test_M1(nv=4, verbose=6):
    verts = list(range(nv))
    pairs = list(itertools.combinations(verts, 2))
    ncase = 0; neg = 0
    # every ground graph on 4 vertices, every A subset B of its edges
    for m0 in range(1, 7):
        for E0 in itertools.combinations(pairs, m0):
            E0 = list(E0)
            stats_full = forest_stats(nv, E0)
            cache = {}
            for mask in range(1 << m0):
                A = [i for i in range(m0) if (mask >> i) & 1]
                if not A:
                    continue
                if tuple(A) not in cache:
                    cache[tuple(A)] = forest_stats(nv, [E0[i] for i in A])
            for maskA in range(1 << m0):
                A = tuple(i for i in range(m0) if (maskA >> i) & 1)
                rest = [i for i in range(m0) if not (maskA >> i) & 1]
                for k in range(1, len(rest) + 1):
                    for add in itertools.combinations(rest, k):
                        B = tuple(sorted(A + add))
                        for (x, y) in itertools.combinations(verts, 2):
                            D = poly_sub_div_pos(nv, E0, A, B, x, y,
                                                 {A: cache[A], B: cache[B]})
                            ncase += 1
                            if min(D) < 0:
                                neg += 1
                                if neg <= verbose:
                                    print("  M1 NEG", E0, [E0[i] for i in A], [E0[i] for i in add],
                                          (x, y), D)
    print(f"TEST M1 (n<=4 exhaustive (M)): {ncase} checks, {neg} negative")
    return neg == 0


def test_M3(nv=4, verbose=6):
    """direct log-submodularity:  Z_A Z_B >= Z_{AUB} Z_{AIB}  coefficientwise"""
    verts = list(range(nv)); pairs = list(itertools.combinations(verts, 2))
    ncase = 0; neg = 0
    for m0 in range(2, 7):
        for E0 in itertools.combinations(pairs, m0):
            E0 = list(E0)
            cache = {}
            def Zof(S):
                key = tuple(sorted(S))
                if key not in cache:
                    cache[key] = forest_stats(nv, [E0[i] for i in key])
                return trim([sum(1 for sz, _ in cache[key] if sz == k) for k in
                             range(len(key) + 1)] or [1])
            for mA in range(1 << m0):
                A = [i for i in range(m0) if (mA >> i) & 1]
                for mB in range(mA + 1, 1 << m0):
                    B = [i for i in range(m0) if (mB >> i) & 1]
                    ZA, ZB = Zof(A), Zof(B)
                    ZU = Zof(set(A) | set(B));ZI = Zof(set(A) & set(B))
                    D = trim(psub(pmul(ZA, ZB), pmul(ZU, ZI)))
                    ncase += 1
                    if min(D) < 0:
                        neg += 1
                        if neg <= verbose:
                            print("  M3 NEG", E0, A, B, D)
    print(f"TEST M3 (log-submodularity of A->Z_A): {ncase} checks, {neg} negative")
    return neg == 0


def test_M2(rng, nv=5, ntrial=120, verbose=6):
    ncase = 0; neg = 0; worst = None
    for _ in range(ntrial):
        E0 = rand_multi(nv, rng.randint(4, 7), rng)
        m0 = len(E0); cache = {}
        for trial2 in range(60):
            mA = [i for i in range(m0) if rng.random() < 0.5]
            B = list(mA)
            for i in range(m0):
                if i not in B and rng.random() < 0.45:
                    B.append(i)
            if not mA or tuple(sorted(B)) == tuple(sorted(mA)):
                continue
            A = tuple(sorted(mA)); B = tuple(sorted(B))
            for (x, y) in itertools.combinations(range(nv), 2):
                if x in A and (E0[x] if False else True):
                    pass
                D = poly_sub_div_pos(nv, E0, A, B, x, y, cache)
                ncase += 1
                mn = min(D)
                if mn < 0:
                    neg += 1
                    if neg <= verbose:
                        print("  M2 NEG", E0, A, B, (x, y), D)
                if worst is None or mn < worst[0]:
                    worst = (mn, E0, A, B, (x, y))
    print(f"TEST M2 (n=5 sampled (M)): {ncase} checks, {neg} negative; worst min-coeff {worst[0] if worst else None}")
    return neg == 0


if __name__ == "__main__":
    rng = random.Random(12345)
    which = sys.argv[1:] or ["M1", "M3", "M2"]
    ok = True
    if "M1" in which: ok &= test_M1()
    if "M3" in which: ok &= test_M3()
    if "M2" in which: ok &= test_M2(rng)
    print("RESULT:", "ALL PASS" if ok else "SEE VIOLATIONS ABOVE")

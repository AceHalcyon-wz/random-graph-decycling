"""
R1209-B : THE EXACT IDENTITY.

For a graph A, a NEW edge e={p,q} not in A, and x,y in V(A), let
    Z_A(t)      = sum_{F forest of A} t^|F|
    N_A(x,y)    = sum_{F forest of A, x<->y} t^|F|
    P_A(x,y)    = N_A(x,y)/Z_A(x,y)          (arboreal-gas two-point function)
and let  N(A; p,q,x,y) := Z_{-X} Z_{-Y} - Z_BAD Z  with X=[p<->q], Y=[x<->y]
(the compensation polynomial of the file's R1191-A, terminal order (p,q | x,y)).

Then the exact identity is
        P_{A+e}(x,y) - P_A(x,y)   =   t * N(A; p,q,x,y) / ( Z_A * Z_{A+e} ),
because Z_{A+e} = Z_A + t Z_{-X}.

CONSEQUENCE (the headline reformulation):
    compensation inequality N(A;p,q,x,y) >= 0  for all t>0
    <=>  the arboreal-gas two-point function P(x<->y) is MONOTONE NONDECREASING
         under adding an edge, for every graph, every new edge, every pair x,y.
And by chaining single additions this is equivalent to log-submodularity of
A |-> Z_{(V,A)}(t) on 2^E, i.e. to the all-pairs Rayleigh property R1207.
Moreover: positive correlation of arboreal-gas connectivity (Ayyer-Linusson-Ravichandran
arXiv:2509.18788 Conj 7.1, OPEN) implies it, and it is strictly weaker than Conj 7.1
(the slack term is exactly the crossing mass).
"""
import itertools, random, sys
from na_comp_rayleigh import trim, pmul, psub, all_simple, rand_multi
from na_comp_rayleigh import five_class, forest_data_fast


def ZA_NA(nv, edges, x, y):
    """(Z, N) polys for the graph (range(nv), edges)"""
    m = len(edges)
    Z = [0] * (m + 1); N = [0] * (m + 1)
    e0 = [a for a, b in edges]; e1 = [b for a, b in edges]
    for mask in range(1 << m):
        p = list(range(nv)); sz = 0; ok = True
        for q in range(m):
            if (mask >> q) & 1:
                sz += 1
                def f(a, p=p):
                    while p[a] != a:
                        p[a] = p[p[a]]; a = p[a]
                    return a
                ra, rb = f(e0[q]), f(e1[q])
                if ra == rb:
                    ok = False; break
                p[ra] = rb
        if not ok:
            continue
        Z[sz] += 1
        def f2(a, p=p):
            while p[a] != a:
                p[a] = p[p[a]]; a = p[a]
            return a
        if f2(x) == f2(y):
            N[sz] += 1
    return trim(Z), trim(N)


def check(nv, A, p, q, x, y):
    ZA, NA = ZA_NA(nv, A, x, y)
    B = A + [(p, q)]
    ZB, NB = ZA_NA(nv, B, x, y)
    # LHS numerator:  NB*ZA - NA*ZB   (>=0 <=> P_B >= P_A)
    LHS = trim(psub(pmul(NB, ZA), pmul(NA, ZB)))
    F = five_class(nv, A, p, q, x, y)
    Ncomp = trim(psub(pmul(F["notX"], F["notY"]), pmul(F["BAD"], F["Z"])))
    # predicted:  LHS == t * Ncomp   (since Z_A*Z_B denominator; identity is exact)
    pred = trim([0] + Ncomp)
    return LHS, pred, (LHS == pred)


rng = random.Random(2718)
bad = 0; nc = 0
cases = []
for nv in range(3, 6):
    for G in all_simple(nv):
        if 1 <= len(G) <= 6:
            for (p, q) in [(p, qq) for p in range(nv) for qq in range(nv) if p < qq
                           and (p, qq) not in G and (qq, p) not in G][:4]:
                for (x, y) in [(a, b) for a in range(nv) for b in range(nv) if a < b][:6]:
                    if (x, y) == (p, q):
                        continue
                    cases.append((nv, G, p, q, x, y))
rng.shuffle(cases)
for (nv, A, p, q, x, y) in cases[:4000]:
    L, Pd, ok = check(nv, A, p, q, x, y)
    nc += 1
    if not ok:
        bad += 1
        if bad <= 4:
            print("IDENTITY FAIL", nv, A, (p, q), (x, y), "LHS", L, "t*N", Pd)
print(f"R1209-B identity check: {nc} (A,newedge,x,y) instances, {bad} mismatches")
print("=> compensation inequality  <=>  'the arboreal gas two-point function is "
      "monotone under edge addition'  :  " + ("CONFIRMED EXACTLY" if bad == 0 else "FAILED"))

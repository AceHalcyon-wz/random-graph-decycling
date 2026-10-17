"""
R1259. Piecewise-sign test for the P-step data of SP two-terminal networks.

For a two-terminal SP network N (terminals 0,1) and edges e,f we split the four
forest sums by the connectivity of the terminals into A^xy (a NOT~ b) and B^xy
(a ~ b), and form
    Delta^A = A^10 A^01 - A^00 A^11,  Delta^B = B^10 B^01 - B^00 B^11,
    C = A^10 B^01 + B^10 A^01 - A^00 B^11 - B^00 A^11,   (so Delta = Delta^A+C+Delta^B)
as MULTIVARIATE polynomials in the weights of the edges other than e,f.

R1257c found, on structured pieces, min Delta^A = 1 (never negative) while C and
Delta^B go negative.  Here we test the candidate lemma
    "SP two-terminal network  =>  Delta^A coefficientwise >= 0"
on random S/P generated networks (all non-parallel pairs), and count how often
C, Delta^B are negative for contrast.  ASCII only (D-79).
"""
import sys, random, itertools
sys.path.insert(0, '.')
import research.r1250_multivar_delta as M
from research.r1257c_parallel_coeff import class_poly, poly_add, minc
from research.r1251_sp_conjecture import gen_sp


def piece_signs(n, edges, ie, jf):
    r = class_poly(n, edges, ie, jf, 0, 1)
    nv = len(edges) - 2
    A = {c: r[(c, 0)] for c in range(4)}
    B = {c: r[(c, 1)] for c in range(4)}
    dA = M.poly_sub(M.poly_mul(A[1], A[2], nv), M.poly_mul(A[0], A[3], nv))
    dB = M.poly_sub(M.poly_mul(B[1], B[2], nv), M.poly_mul(B[0], B[3], nv))
    C = M.poly_sub(poly_add(M.poly_mul(A[1], B[2], nv), M.poly_mul(B[1], A[2], nv)),
                   poly_add(M.poly_mul(A[0], B[3], nv), M.poly_mul(B[0], A[3], nv)))
    return minc(dA), minc(C), minc(dB)


def main():
    rng = random.Random(20261015)
    tot = 0
    negA = negC = negB = 0
    examples = []
    trials = 0
    while tot < 400 and trials < 6000:
        trials += 1
        n, edges = gen_sp(rng.randrange(3, 9), rng)
        m = len(edges)
        if m > 10:
            continue
        for ie, jf in itertools.combinations(range(m), 2):
            if edges[ie] == edges[jf]:
                continue
            mA, mC, mB = piece_signs(n, edges, ie, jf)
            tot += 1
            if mA is not None and mA < 0:
                negA += 1
                if len(examples) < 8:
                    examples.append(("dA", n, edges, edges[ie], edges[jf], mA))
            if mC is not None and mC < 0:
                negC += 1
            if mB is not None and mB < 0:
                negB += 1
    print("SP two-terminal pieces (random S/P, m<=10): pairs=%d" % tot, flush=True)
    print("  Delta^A has a negative coefficient : %d  (candidate lemma violations)"
          % negA, flush=True)
    print("  C       has a negative coefficient : %d" % negC, flush=True)
    print("  Delta^B has a negative coefficient : %d" % negB, flush=True)
    for e in examples:
        print("   dA<0 example:", e, flush=True)


if __name__ == "__main__":
    main()

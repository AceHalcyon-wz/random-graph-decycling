"""
R1251. Conjecture test: is Delta_ef coefficientwise nonnegative
(a) per monomial (multivariate), (b) in the uniform specialization,
EXACTLY for series-parallel (K4-minor-free) graphs?

Generator: random two-terminal series/parallel network build (start from one edge;
each step either subdivides a random edge (series) or adds a parallel copy).
Parallel edges are allowed (multigraph); only NON-PARALLEL edge pairs are tested,
because the four-corner identity requires {e,f} independent (R1249(d)/D-116).

For each generated graph: all non-parallel pairs -> multivariate Delta via
research/r1250_multivar_delta.check ; report #negative monomials.
ASCII only (D-79).
"""
import sys, random, itertools
sys.path.insert(0, '.')
import research.r1250_multivar_delta as M


def gen_sp(steps, rng):
    edges = [(0, 1)]
    n = 2
    for _ in range(steps):
        i = rng.randrange(len(edges))
        a, b = edges[i]
        if rng.random() < 0.5:
            # series: (a,b) -> (a,x),(x,b)
            x = n; n += 1
            edges[i] = (a, x)
            edges.append((x, b))
        else:
            # parallel: add a copy of edge i
            edges.append((a, b))
    return n, edges


def parallel(e, f):
    return tuple(sorted(e)) == tuple(sorted(f))


def main():
    rng = random.Random(20261010)
    tot_pairs = 0
    tot_neg = 0
    bad = []
    for trial in range(24):
        n, edges = gen_sp(rng.randrange(3, 7), rng)
        if len(edges) > 11:
            continue
        nneg_here = 0
        npairs = 0
        for ie, if_ in itertools.combinations(range(len(edges)), 2):
            if parallel(edges[ie], edges[if_]):
                continue
            _, nd, nneg, D = M.check(n, edges, ie, if_)
            npairs += 1
            nneg_here += nneg
            if nneg:
                bad.append((trial, n, edges, edges[ie], edges[if_], nneg))
        tot_pairs += npairs
        tot_neg += nneg_here
        print("trial %2d  n=%-3d m=%-3d pairs=%-4d neg-monomials=%d  edges=%s"
              % (trial, n, len(edges), npairs, nneg_here, edges), flush=True)
    print()
    print("TOTAL: pairs=%d  negative-monomial-coeffs=%d  violating pairs=%d"
          % (tot_pairs, tot_neg, len(bad)))
    for b in bad[:10]:
        print("  VIOLATION", b)


if __name__ == "__main__":
    main()

"""
R1250. Strongest form of the refined target:
is Delta_ef(w) coefficientwise nonnegative PER MONOMIAL in all edge weights?

Delta_ef = Z_10*Z_01 - Z_00*Z_11  (R1212-A), a polynomial in the m-2 weights other than w_e,w_f.
Uniform-coefficientwise (R1248/R1249) already holds for ~1990 pairs. Here we test the
much stronger multivariate statement. A single negative monomial coefficient would show
that cancellations are essential (i.e. the coefficientwise route cannot be strengthened
to a monomial-wise injection).

Implementation: enumerate acyclic edge subsets (DFS + rollback union-find), bucket each
forest by (e in F?, f in F?), accumulate monomials over the other m-2 weights as dicts
keyed by exponent tuples. ASCII only (D-79).
"""
import sys, itertools
sys.path.insert(0, '.')


def forests_by_class(n, edges, ie, if_):
    """Return (Z00, Z10, Z01, Z11) as dicts exponent-tuple -> int coefficient,
    where exponents are over edges excluding e and f.

    Rollback union-find: NO path compression (path compression is not undoable and
    silently corrupts the partition on rollback).  Stack-based undo of parent writes.
    """
    others = [i for i in range(len(edges)) if i != ie and i != if_]
    pos = {g: k for k, g in enumerate(others)}
    classes = {0: {}, 1: {}, 2: {}, 3: {}}   # bit0: e in F, bit1: f in F
    parent = list(range(n))
    hist = []

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    m = len(edges)
    exp0 = tuple([0] * len(others))

    def rec(i, exp, cls):
        if i == m:
            d = classes[cls]
            d[exp] = d.get(exp, 0) + 1
            return
        # skip edge i
        rec(i + 1, exp, cls)
        # take edge i if acyclic
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
            hist.append(rb)
            if i == ie:
                rec(i + 1, exp, cls | 1)
            elif i == if_:
                rec(i + 1, exp, cls | 2)
            else:
                k = pos[i]
                ne = list(exp)
                ne[k] += 1
                rec(i + 1, tuple(ne), cls)
            parent[hist.pop()] = rb

    rec(0, exp0, 0)
    return classes[0], classes[1], classes[2], classes[3]


def poly_mul(p, q, nvar):
    r = {}
    for ep, cp in p.items():
        for eq, cq in q.items():
            e = tuple(ep[i] + eq[i] for i in range(nvar))
            r[e] = r.get(e, 0) + cp * cq
    return r


def poly_sub(p, q):
    r = dict(p)
    for e, c in q.items():
        r[e] = r.get(e, 0) - c
        if r[e] == 0:
            del r[e]
    return r


def check(n, edges, ie, if_):
    m = len(edges)
    Z00, Z10, Z01, Z11 = forests_by_class(n, edges, ie, if_)
    nvar = m - 2
    A = poly_mul(Z10, Z01, nvar)
    B = poly_mul(Z00, Z11, nvar)
    D = poly_sub(A, B)
    neg = [(e, c) for e, c in D.items() if c < 0]
    return len(Z00) + len(Z10) + len(Z01) + len(Z11), len(D), len(neg), D


def main():
    tests = []
    K4 = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    tests.append(("K4", K4))
    C5 = (5, [(i, (i + 1) % 5) for i in range(5)])
    tests.append(("C5", C5))
    K23 = (5, [(i, 2 + j) for i in range(2) for j in range(3)])
    tests.append(("K23", K23))
    K5 = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    tests.append(("K5", K5))
    W5 = (6, [(i, (i + 1) % 5) for i in range(5)] + [(5, i) for i in range(5)])
    tests.append(("W5", W5))
    Q3 = (8, [(v, v ^ (1 << b)) for v in range(8) for b in range(3) if v < (v ^ (1 << b))])
    tests.append(("Q3", Q3))
    Pet = (10, [(0,1),(1,2),(2,3),(3,4),(4,0),(5,7),(7,9),(9,6),(6,8),(8,5),
                (0,5),(1,6),(2,7),(3,8),(4,9)])
    tests.append(("Petersen", Pet))
    C7 = (7, [(i, (i + 1) % 7) for i in range(7)])
    tests.append(("C7", C7))

    for (name, (n, edges)) in tests:
        pairs = [(ie, if_) for ie, if_ in itertools.combinations(range(len(edges)), 2)
                 if set(edges[ie]) & set(edges[if_]) != set() or True]
        # test all pairs if few, else a sample incl. adjacent (share a vertex) and disjoint
        if len(pairs) > 24:
            rng = __import__('random').Random(7)
            adj = [(i, j) for i in range(len(edges)) for j in range(i + 1, len(edges))
                   if set(edges[i]) & set(edges[j])]
            dis = [(i, j) for i in range(len(edges)) for j in range(i + 1, len(edges))
                   if not (set(edges[i]) & set(edges[j]))]
            pairs = rng.sample(adj, min(6, len(adj))) + rng.sample(dis, min(6, len(dis)))
        totneg = 0; worst = 0; ntested = 0
        for (ie, if_) in pairs:
            _, nd, nneg, D = check(n, edges, ie, if_)
            ntested += 1
            totneg += nneg
            if nneg:
                neg = [(e, c) for e, c in D.items() if c < 0]
                mn = min(c for _, c in neg)
                worst = min(worst, mn) if worst else mn
                print("  NEG MONOMIAL %s e=%s f=%s  count=%d  min=%d  ex=%s"
                      % (name, edges[ie], edges[if_], nneg, mn, neg[:3]), flush=True)
        print("%-9s n=%-3d pairs=%-3d  neg-monomial-coeffs=%d  worst=%s"
              % (name, n, ntested, totneg, worst), flush=True)


if __name__ == "__main__":
    main()

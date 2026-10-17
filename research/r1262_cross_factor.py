"""
R1262. CROSS 2-cut factorization of Delta_ef.

Let G = N1 ||_{ab} N2 (common vertices exactly {a,b}, disjoint edge sets) and let
e in E(N1), f in E(N2) -- the "separated" case, which R1261b showed is the ONLY
case occurring in the stuck family.  For a two-terminal network N with terminals
a,b and one distinguished edge e put

    A^s(N,e) = sum over forests F of N with (e in F) = s and a NOT~ b, of
               prod_{g in F, g != e} w_g,      (s = 0,1)
    B^s(N,e) = the same with a ~ b,
    X(N,e)   = A^1 B^0 - A^0 B^1.

Splitting a forest of G into F1 sqcup F2 (valid unless both sides connect a,b)
and using that only N1 sees e and only N2 sees f gives the factorization

    Delta_G(e,f) = X(N1,e) * X(N2,f).

Hence "Delta_G coefficientwise >= 0" follows from the ONE-EDGE statement
"X(N,e) coefficientwise >= 0" for the two pieces.  Exact Fractions; ASCII (D-79).
"""
import sys
from fractions import Fraction
import random, itertools
sys.path.insert(0, '.')
from research.r1254b_series_identity import delta_num


def one_edge_data(n, edges, wlist, a, b, ie):
    """Return (A0,A1,B0,B1) for a two-terminal network with one distinguished edge ie."""
    m = len(edges)
    parent = list(range(n))
    res = {0: [Fraction(0), Fraction(0)], 1: [Fraction(0), Fraction(0)]}  # cls -> [A,B]

    def find(t):
        while parent[t] != t:
            t = parent[t]
        return t

    def rec(i, cls, acc):
        if i == m:
            res[cls][1 if find(a) == find(b) else 0] += acc
            return
        rec(i + 1, cls, acc)
        p, q = edges[i]
        rp, rq = find(p), find(q)
        if rp != rq:
            parent[rq] = rp
            if i == ie:
                rec(i + 1, 1, acc)
            else:
                rec(i + 1, cls, acc * wlist[i])
            parent[rq] = rq

    rec(0, 0, Fraction(1))
    A0, A1 = res[0][0], res[1][0]
    B0, B1 = res[0][1], res[1][1]
    return A0, A1, B0, B1


def X_of(n, edges, wlist, a, b, ie):
    A0, A1, B0, B1 = one_edge_data(n, edges, wlist, a, b, ie)
    return A1 * B0 - A0 * B1


def check(name, n, Efull, W, a, b, E1, e, f):
    ieG = Efull.index(e); jfG = Efull.index(f)
    lhs = delta_num(n, Efull, [W[g] for g in Efull], ieG, jfG)
    ie1 = E1.index(e)
    E2 = [g for g in Efull if g not in E1]
    jf2 = E2.index(f)
    x1 = X_of(n, E1, [W[g] for g in E1], a, b, ie1)
    x2 = X_of(n, E2, [W[g] for g in E2], a, b, jf2)
    ok = (lhs == x1 * x2)
    print("  %-12s a=%d b=%d e=%s f=%s  LHS=%s X1*X2=%s %s"
          % (name, a, b, e, f, lhs, x1 * x2, "OK" if ok else "MISMATCH"), flush=True)
    return ok


def main():
    rng = random.Random(20261018)
    C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    L3 = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
    L4 = [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7),
          (0, 4), (1, 5), (2, 6), (3, 7)]
    K23 = [(i, 2 + j) for i in range(2) for j in range(3)]
    th = [(0, 1), (0, 4), (4, 1), (0, 5), (5, 1)]
    cases = [
        ("C4", 4, C4, 0, 2, [(0, 1), (1, 2)], (0, 1), (2, 3)),
        ("C4", 4, C4, 1, 3, [(1, 2), (2, 3)], (1, 2), (3, 0)),
        ("L3", 6, L3, 1, 4, [(0, 1), (0, 3), (1, 4), (3, 4)], (0, 3), (2, 5)),
        ("L3", 6, L3, 1, 4, [(0, 1), (0, 3), (1, 4), (3, 4)], (0, 1), (2, 5)),
        ("L4", 8, L4, 1, 5, [(0, 1), (0, 4), (1, 5), (4, 5)], (0, 1), (2, 6)),
        ("K23", 5, K23, 0, 1, [(0, 2), (1, 2)], (0, 2), (1, 3)),
        ("theta122", 6, th, 0, 1, [(0, 4), (4, 1)], (0, 4), (0, 5)),
        ("theta122", 6, th, 0, 1, [(0, 4), (4, 1)], (4, 1), (5, 1)),
        ("theta122", 6, th, 0, 1, [(0, 1)], (0, 1), (0, 4)),
    ]
    good = tot = 0
    for (name, n, Efull, a, b, E1, e, f) in cases:
        W = {g: Fraction(rng.randint(1, 7), rng.randint(1, 5)) for g in Efull}
        r = check(name, n, Efull, W, a, b, E1, e, f)
        tot += 1
        good += 1 if r else 0
    print("CROSS FACTORIZATION: %d/%d verified exactly" % (good, tot), flush=True)


if __name__ == "__main__":
    main()

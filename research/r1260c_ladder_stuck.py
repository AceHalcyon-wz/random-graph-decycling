"""
R1260c. The "stuck family" of R1260(b) -- the only remaining gap of the SP route --
tested directly in the MULTIVARIATE (per-monomial) setting.

Main member: the ladder L_k = P_k x P_2 with e,f the two END RUNGS (then all four
corners, i.e. all degree-2 vertices, are endpoints of e or f, so the elementary
reduction stops).  Cycles C_n with "opposite"/covering pairs are the other members.
We check, for each pair, whether Delta_ef(w) has any negative monomial.
ASCII only (D-79).
"""
import sys, itertools
sys.path.insert(0, '.')
import research.r1250_multivar_delta as M


def ladder(k):
    # top 0..k-1, bottom k..2k-1; rungs (i, k+i); rails (i,i+1),(k+i,k+i+1)
    E = []
    for i in range(k):
        E.append((i, k + i))
    for i in range(k - 1):
        E.append((i, i + 1))
        E.append((k + i, k + i + 1))
    return 2 * k, E


def test(name, n, edges, pairs):
    for (e, f) in pairs:
        ie = edges.index(e); jf = edges.index(f)
        cnt, nd, nneg, D = M.check(n, edges, ie, jf)
        print("  %-10s e=%-9s f=%-9s monomials=%-5d min=%s neg=%d"
              % (name, e, f, nd, (min(D.values()) if D else None), nneg), flush=True)


def main():
    for k in (3, 4):
        n, E = ladder(k)
        rung = [(i, k + i) for i in range(k)]
        pairs = [(rung[0], rung[k - 1]), (rung[0], rung[1]), (rung[0], E[-1])]
        test("L%d" % k, n, E, pairs)
    for n in (4, 5, 6):
        E = [(i, (i + 1) % n) for i in range(n)]
        test("C%d" % n, n, E, [(E[0], E[n // 2]), (E[0], E[1]), (E[0], E[n - 1])])


if __name__ == "__main__":
    main()

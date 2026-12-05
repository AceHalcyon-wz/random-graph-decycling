"""R2463: no-go gate for the terminal-projection lattice route.

Claim tested: for connected alpha and a split (F,G), is cl(F) join cl(G) = e
in the 5-element terminal partition lattice {n,a,b,c,e}?
Counterexample: alpha = K_{1,3} with center 0, terminals u=1,v=2,w=3,
F={01}, G={02,03}: cl(F)=n, cl(G)=b, join=b != e, although alpha is connected.
Reason: the terminal projection forgets shared non-terminal vertices
(vertex 0 carries both v and w connections).

Output: violation count and the first witness.
"""
import itertools
import suffix_injection as S

OPS = ["n", "a", "b", "c", "e"]


def join(P, Q):
    if P == "n":
        return Q
    if Q == "n":
        return P
    if P == "e" or Q == "e":
        return "e"
    if P == Q:
        return P
    return "e"


def scan(n, u, v, w, edges, rec):
    bad = 0
    witness = None
    for F, G in S.enumerate_splits(edges):
        pF = S.Multi(n, F).forest()
        pG = S.Multi(n, G).forest()
        if pF is None or pG is None:
            continue
        cF = S.cl_of(pF, u, v, w)
        cG = S.cl_of(pG, u, v, w)
        if join(cF, cG) != "e":
            bad += 1
            if witness is None:
                witness = (cF, cG, F, G)
    rec[0] += 1
    rec[1] += bad
    if bad and rec[2] is None:
        rec[2] = dict(n=n, u=u, v=v, w=w, edges=edges,
                      cF=witness[0], cG=witness[1], F=witness[2], G=witness[3])


def main():
    rec = [0, 0, None]
    for n in (3, 4):
        for e in S.multigraphs(n, 2 * n - 2, 2):
            for t in [(a, b, c) for a in range(n) for b in range(n) for c in range(n)
                      if len({a, b, c}) == 3 and a < c]:
                scan(n, *t, e, rec)
    print("records", rec[0], "join violations", rec[1])
    print("first witness", rec[2])
    assert rec[1] > 0


if __name__ == "__main__":
    main()

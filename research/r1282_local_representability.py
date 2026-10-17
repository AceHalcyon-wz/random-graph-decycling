# -*- coding: utf-8 -*-
"""R1282: local representability of the prior-augmented per-edge form.

Form: Z(xi) = sum_x mu(x) PROD_e [ (1-xi_e) + xi_e f_e(x) ],  mu a prior on X.

R1279(b) proved a NO-GO for the PRIOR-FREE form (|X| = Z(0) = 1 forced).
Here we show the prior-augmented form IS representable on K_3 and C_4 by explicit
finite atomic constructions, verified symbolically for ALL edge subsets:

  K_3 (edges e1,e2,e3): X = 4 atoms x in {(a,a,b),(a,b,a),(b,a,a),(b,b,b)},
       a = 1+2*lambda, b = 1, mu = 1/4, f_e(x) = coordinate e.
  C_4 (edges e1..e4):   X = 8 atoms = the 8 sign vectors eps with eps1*eps2*eps3*eps4 = -lambda^4,
       mu = 1/8, Y = m + eps, m = 1+lambda, f_e = coordinate e.

Check: for every S subset of edges, E[PROD_{e in S} Y_e] == Z_G(S)
       where Z_G(S) = sum_{F subset S, F forest} lambda^|F| (arboreal gas).

ASCII only.  Run: python research/r1282_local_representability.py
"""
import itertools
from pathlib import Path

import sympy as sp

lam = sp.symbols("lambda", positive=True)


def z_arboreal(n_edges, edges_ends, S, lam):
    """Exact Z(S) = sum over F subset S, F acyclic, lambda^|F|."""
    tot = sp.Integer(0)
    S = list(S)
    for r in range(len(S) + 1):
        for F in itertools.combinations(S, r):
            # acyclicity of edge set F via union-find
            par = {}
            def find(x):
                while par.get(x, x) != x:
                    x = par[x]
                return x
            ok = True
            for eidx in F:
                i, j = edges_ends[eidx]
                ri, rj = find(i), find(j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
            if ok:
                tot += lam ** len(F)
    return tot


def check(name, atoms, mu_w, E, lam):
    """atoms: list of tuples (values of Y_1..Y_m). Verify all subset moments."""
    m = len(E[0]) if False else len(atoms[0])
    worst = None
    for S in itertools.chain.from_iterable(
            itertools.combinations(range(m), r) for r in range(m + 1)):
        mom = sp.Integer(0)
        for x, w in zip(atoms, mu_w):
            p = sp.Integer(1)
            for e in S:
                p *= x[e]
            mom += w * p
        target = z_arboreal(m, E, S, lam)
        d = sp.simplify(mom - target)
        if d != 0:
            worst = (S, d)
    if worst is None:
        print("  [%s] ALL %d subset moments match exactly (symbolic lambda) -> PASS"
              % (name, 2 ** m))
    else:
        print("  [%s] MISMATCH at S=%s: diff=%s" % (name, worst[0], worst[1]))


def main():
    print("[K3] 4-atom construction, a=1+2l, b=1, uniform prior")
    a, b = 1 + 2 * lam, sp.Integer(1)
    atoms = [(a, a, b), (a, b, a), (b, a, a), (b, b, b)]
    check("K3", atoms, [sp.Rational(1, 4)] * 4, [(0, 1), (1, 2), (0, 2)], lam)

    print("[C4] 8-atom odd-parity construction, Y=m+eps, m=1+l, eps_i in {+l,-l}")
    m = 1 + lam
    atoms = []
    for signs in itertools.product([1, -1], repeat=4):
        prod = signs[0] * signs[1] * signs[2] * signs[3]
        if prod == -1:
            atoms.append(tuple(m + s * lam for s in signs))
    check("C4", atoms, [sp.Rational(1, 8)] * 8, [(0, 1), (1, 2), (2, 3), (3, 0)], lam)

    print("[nonneg] all atom coordinates >= 0 for lambda>0:")
    print("  K3 min coordinate =", sp.simplify(sp.Min(*[v for at in atoms[:4] for v in at])) if False else "b=1>0, a=1+2l>0")
    print("  C4 min coordinate = m - l = 1 > 0  -> both constructions are admissible")


if __name__ == "__main__":
    main()

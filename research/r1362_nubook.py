# -*- coding: utf-8 -*-
"""
R1362 -- per-monomial ledger of the X_a cancellation (case 2, e = (a,x)).

For each monomial nu (edge-multiplicity vector on N = H + star edges):
    Coeff_Xa[nu] = sum over star-complementary pairs (f, F') with
                   mult(f) + mult(F') = nu  of  K(f, F')
    K(f, F') = [a1(F)] * [g !~ b](F') - [s1(F)]
with F = f + e (forest of N, a !~ x), f enumerated over forests of N with
a !~ x; F' any forest of N; star uses complementary to (1,1).

Claim under study: Coeff_Xa[nu] >= 0 for all nu (equivalent to X_a >=coeff 0
in the b/a-symmetric variables).  This script prints the ledgers of the
monomials containing negative contributions, to locate the compensation.

Usage: python research/r1362_nubook.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom


def main(trials=3, seed=1362, show=4):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    badcase = ([(1, 2), (1, 3), (1, 5), (2, 5)], 4)
    cases = [badcase]
    for _ in range(trials - 1):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        cases.append((H, x))
    for ci, (H, x) in enumerate(cases):
        e = (a, x)
        star = [(g, y1), (g, y2)]
        edges = H + star
        m = len(edges)
        # f-side: forests of N with a !~ x  (F = f + e)
        Fsides = []
        for mask in forests(n, edges):
            find = comps(n, edges, mask)
            if find(a) == find(x):
                continue
            exps = monom(m, mask)
            sb = (exps[-2], exps[-1])
            # class of F = f + e: merge ax
            fa3 = (find(g) != find(a)) and (find(g) != find(x))
            fa4 = fa3 and (find(g) != find(b)) and \
                (find(a) != find(b)) and (find(x) != find(b))
            Fsides.append((tuple(exps), sb, fa3, fa4))
        Gsides = []
        for mask in forests(n, edges):
            find = comps(n, edges, mask)
            exps = monom(m, mask)
            s = (exps[-2], exps[-1])
            gb = find(g) == find(b)
            Gsides.append((tuple(exps), s, gb))
        ledger = {}
        for (ef, sb, fa3, fa4) in Fsides:
            for (eg, s, gb) in Gsides:
                if (sb[0] + s[0], sb[1] + s[1]) != (1, 1):
                    continue
                K = (1 if fa3 else 0) * (0 if gb else 1) - \
                    (1 if fa4 else 0)
                if K == 0:
                    continue
                nu = tuple(u + v for u, v in zip(ef, eg))
                ledger.setdefault(nu, [])
                ledger[nu].append((K, sb, s, fa4))
        # find monomials CONTAINING negative entries (compensation sites)
        negs = []
        for nu, entries in ledger.items():
            tot = sum(K for (K, _, _, _) in entries)
            hasneg = any(K < 0 for (K, _, _, _) in entries)
            if hasneg:
                negs.append((tot, nu, entries))
        negs.sort(key=lambda t: t[0])
        print(f"== case {ci}: H={H} x={x} ==")
        print(f"   monomials with entries: {len(ledger)}, "
              f"containing-negative: {len(negs)}")
        for (tot, nu, entries) in negs[:show]:
            print(f"   NU total={tot} nu={nu}")
            for (K, sb, s, fa4) in entries:
                if K != 0:
                    print(f"      K={K} sb={sb} s={s} f4={fa4}")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1362
    main(tr, sd)

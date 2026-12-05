# -*- coding: utf-8 -*-
"""R1720-A: arboreal-gas covariance as a 2x2 determinant (Pluecker form).

For distinct edges e, f of a multigraph G and t >= 0 set
    Z    = sum_{F forest} t^{|F|},
    z_S  = sum_{F subset E \\ {e,f},  F cup S forest} t^{|F|},   S subset {e,f}.
Then Z = z00 + t z10 + t z01 + t^2 z11 and

    p_e = (t z10 + t^2 z11)/Z,  p_f = (t z01 + t^2 z11)/Z,  p_ef = t^2 z11 / Z,

so exactly

    Cov(1_e, 1_f) = t^2 (z00 z11 - z10 z01) / Z^2 .

Hence Kahn's k = 2 (edge negative correlation of the arboreal gas) is
EQUIVALENT to the 2x2 determinant inequality

    z10 z01 >= z00 z11        (Pluecker / total positivity of contraction minors).

The script verifies the identity exactly (Fraction arithmetic, four values of t)
and reports the coefficientwise sign of  z10 z01 - z00 z11 .
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def pmul(a, b):
    if not a or not b:
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def psub(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] -= x
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def is_forest(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru == rv:
                return False
            par[ru] = rv
    return True


def zS(n, edges, forb, forced):
    """sum over F subset E \\ (forb cup forced) with F cup forced a forest, of t^|F|."""
    idx = [i for i in range(len(edges)) if i not in forb and i not in forced]
    poly = [0] * (len(idx) + 1)
    for r in range(len(idx) + 1):
        for comb in itertools.combinations(idx, r):
            mask = 0
            for i in comb:
                mask |= 1 << i
            for i in forced:
                mask |= 1 << i
            if is_forest(n, edges, mask):
                poly[r] += 1
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def ev(p, t):
    s = Fraction(0)
    for c in reversed(p):
        s = s * t + c
    return s


def brute(n, edges, e, f, t):
    m = len(edges)
    Z = Fraction(0)
    Se = Sf = Sef = Fraction(0)
    for mask in range(1 << m):
        if not is_forest(n, edges, mask):
            continue
        w = t ** bin(mask).count('1')
        Z += w
        if mask >> e & 1:
            Se += w
        if mask >> f & 1:
            Sf += w
        if (mask >> e & 1) and (mask >> f & 1):
            Sef += w
    return Sef / Z - (Se / Z) * (Sf / Z)


def main():
    rng = random.Random(2020)
    tests = []
    for L in (3, 4, 5, 6, 7):
        edges = [(i, (i + 1) % L) for i in range(L)]
        tests.append(("C%d-disj" % L, L, edges, 0, 2 % L))
        if L >= 4:
            tests.append(("C%d-adj" % L, L, edges, 0, 1))
    for _ in range(14):
        n = rng.randint(4, 6)
        m = rng.randint(3, 8)
        edges = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            edges.append((u, v))
        e, f = sorted(rng.sample(range(m), 2))
        tests.append(("rand", n, edges, e, f))

    bad = 0
    cw_neg = 0
    rec = []
    for (tag, n, edges, e, f) in tests:
        Z = zS(n, edges, set(), set())
        z00 = zS(n, edges, {e, f}, set())
        z10 = zS(n, edges, {f}, {e})
        z01 = zS(n, edges, {e}, {f})
        z11 = zS(n, edges, set(), {e, f})
        ok = True
        for t in (Fraction(1), Fraction(2), Fraction(3, 2), Fraction(1, 3)):
            lhs = Fraction(0) + sum(c * t ** i for i, c in enumerate(Z))
            a = ev(z00, t)
            b = ev(z10, t)
            c = ev(z01, t)
            d = ev(z11, t)
            c1 = t * t * (a * d - b * c) / (lhs * lhs)
            c2 = brute(n, edges, e, f, t)
            if c1 != c2:
                ok = False
                print("ID MISMATCH %s n=%d e=%d f=%d t=%s : %s vs %s"
                      % (tag, n, e, f, t, c1, c2))
                break
        if not ok:
            bad += 1
        diff = psub(pmul(z10, z01), pmul(z00, z11))
        negs = [i for i, c in enumerate(diff) if c < 0]
        cw_neg += bool(negs)
        rec.append(dict(tag=tag, n=n, m=len(edges), e=e, f=f, Z=Z, z00=z00,
                        z10=z10, z01=z01, z11=z11, diff=diff, neg=negs))
        print("%-9s n=%d m=%2d e=%d f=%d | Z=%s | z00=%s z10=%s z01=%s z11=%s | diff=%s%s"
              % (tag, n, len(edges), e, f, Z, z00, z10, z01, z11, diff,
                 "  <-- NEG" if negs else ""))
    print("\nidentity mismatches %d/%d ; graphs with a negative coefficient %d"
          % (bad, len(tests), cw_neg))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1720a_plucker.json'), 'w', encoding='utf-8') as fh:
        json.dump(rec, fh, indent=2)


if __name__ == '__main__':
    main()

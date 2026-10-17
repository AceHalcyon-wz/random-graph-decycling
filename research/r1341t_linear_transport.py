# -*- coding: utf-8 -*-
"""
R1341-T -- mass test of transport laws for the linear coefficient C_{10}.

Candidates for the graph H* used in  C_{10}(x, d2) ?= 2 Z(H*) II_y1(H*):
  T1: H* = H                       (weights: x, no d2)
  T2: H* = H + (y1,y2)             (g's other edge transported to y1)
  T3: H* = H + (a ,y2)
  T4: H* = H + (b ,y2)
Evaluated VALUE-wise at random integer points (x_e from 1..9, d2 random).

Usage: python research/r1341t_linear_transport.py exh 5
"""
import sys
import itertools
import random
from collections import Counter
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly
from r1341b_level3_lowerbound import build


def eval_poly(P, ws):
    s = Fraction(0)
    for e, c in P.items():
        t = Fraction(c)
        for i, ex in enumerate(e):
            if ex:
                t *= Fraction(ws[i]) ** ex
        s += t
    return s


def Z_II_poly(n, edges, sep, a, b):
    out = build(n, edges, sep, a, b)
    S, Ta, Tb, P, J, Z = out
    return Z, P


def check(n, H_edges, g, a, b, y1, y2, rnd):
    mH = len(H_edges)
    Dg, _ = Dg_poly(n, H_edges, g, a, b, [y1, y2])
    # C10 = linear-in-d_y1 slice; drop the d_y1 slot (it is constant = 1 there)
    C10 = {}
    for e, c in Dg.items():
        if e[mH] == 1:
            key = e[:mH] + e[mH + 1:]
            C10[key] = C10.get(key, 0) + c

    # random point: H-edge weights and d2; keys now have length mH+1
    xs = [rnd.randint(1, 9) for _ in range(mH)]
    d2v = Fraction(rnd.randint(1, 9), rnd.randint(1, 5))
    lhs = eval_poly(C10, xs + [d2v])

    res = {}
    # T1
    Z1, I1 = Z_II_poly(n, [(u, v) for (u, v) in H_edges], y1, a, b)
    rhs1 = 2 * eval_poly(Z1, xs) * eval_poly(I1, xs)
    res['T1'] = (lhs == rhs1)
    # T2: + (y1,y2) with weight d2v
    E2 = [(u, v) for (u, v) in H_edges] + [(y1, y2)]
    Z2, I2 = Z_II_poly(n, E2, y1, a, b)
    rhs2 = 2 * eval_poly(Z2, xs + [d2v]) * eval_poly(I2, xs + [d2v])
    res['T2'] = (lhs == rhs2)
    # T3: + (a,y2)
    E3 = [(u, v) for (u, v) in H_edges] + [(a, y2)]
    Z3, I3 = Z_II_poly(n, E3, y1, a, b)
    rhs3 = 2 * eval_poly(Z3, xs + [d2v]) * eval_poly(I3, xs + [d2v])
    res['T3'] = (lhs == rhs3)
    # T4: + (b,y2)
    E4 = [(u, v) for (u, v) in H_edges] + [(b, y2)]
    Z4, I4 = Z_II_poly(n, E4, y1, a, b)
    rhs4 = 2 * eval_poly(Z4, xs + [d2v]) * eval_poly(I4, xs + [d2v])
    res['T4'] = (lhs == rhs4)
    return res


def mode_exh(nmax=5, seed=37):
    rnd = random.Random(seed)
    stat = Counter()
    fails = []
    for n in range(4, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for m in range(1, min(7, len(free)) + 1):
                for eset in itertools.combinations(free, m):
                    if m >= 6 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        try:
                            r = check(n, list(eset), g, a, b, y1, y2, rnd)
                        except Exception as ex:
                            continue
                        for k, v in r.items():
                            stat[(k, v)] += 1
                        if len(fails) < 6 and not (r['T1'] or r['T2']
                                                   or r['T3'] or r['T4']):
                            fails.append((n, eset, (g, a, b, y1, y2)))
    for k in sorted(stat, key=str):
        print(k, stat[k])
    for f in fails:
        print("NO-LAW:", f)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)

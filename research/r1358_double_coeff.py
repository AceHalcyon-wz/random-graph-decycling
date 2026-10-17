# -*- coding: utf-8 -*-
"""
R1358 -- double first-order coefficient positivity (recursion depth test).

For the w-slice recursion: [w^1]([w_e^1] D_{y1}(H + {y1y2;w} + e))
  == [w_e^1 w_{y1y2}^1] D_{y1}(Hp + e),   Hp = H + [(y1,y2)].

Question: is this double coefficient coefficientwise >= 0 ?
If yes, the j=1 slice positivity of R1357-C2 has a recursive route
(same object family, one edge less); if no, C2 needs a different mechanism.

Usage: python research/r1358_double_coeff.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def norm(P):
    return {e: c for e, c in P.items() if c != 0}


def main(trials=60, seed=1358):
    rnd = random.Random(seed)
    n = 7
    g = 6
    neg = 0
    pos = 0
    mn_all = 10 ** 9
    ex = []
    for trial in range(trials):
        a, b, y1, y2 = rnd.sample(range(6), 4)
        free_pairs = [p for p in itertools.combinations(range(6), 2)
                      if not (set(p) & {a, b})]
        if not free_pairs:
            continue
        e = rnd.choice(free_pairs)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(2, 5)))
        Hp = H + [(y1, y2)]
        idx_y = len(H)
        idx_e = len(Hp)
        try:
            D3, m3 = Dg_poly(n, Hp + [e], y1, a, b, [])
        except Exception:                       # noqa: BLE001
            continue
        assert m3 == len(Hp) + 1
        dd = {}
        for exps, c in D3.items():
            if exps[idx_e] == 1 and exps[idx_y] == 1:
                key = exps[:idx_y] + exps[idx_y + 1:idx_e] + \
                    exps[idx_e + 1:]
                dd[key] = dd.get(key, 0) + c
        dd = norm(dd)
        if not dd:
            continue
        mn = min(dd.values())
        mn_all = min(mn_all, mn)
        if mn < 0:
            neg += 1
            if len(ex) < 5:
                ex.append((H, e, (a, b, y1, y2), mn,
                           sum(1 for c in dd.values() if c < 0)))
        else:
            pos += 1
    print(f"== R1358 double-coefficient: nonneg-cases {pos}, "
          f"neg-cases {neg}, global min {mn_all} ==")
    for t in ex:
        print("DOUBLE-NEG example:", t)


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1358
    main(tr, sd)

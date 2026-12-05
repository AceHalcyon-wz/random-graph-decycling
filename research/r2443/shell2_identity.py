# -*- coding: utf-8 -*-
"""R2443: 单图恒等式 (c2-e2)+(a1+c1)(b1+c1) = P2 + c1^2 + c1 n1 的精确核对.
P2 = sum_{z notin {u,v,w}} mult(uz) mult(zw).
由此 (DC) 的 t^0/t^1/t^2 三壳均显式非负 (t^2 分解为四个非负项)."""
import sys
import os
import random
import json
from itertools import combinations

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "r2442"))
from onesum_shell import zvec  # noqa


def localX(edges, terms):
    u, v, w = terms

    def mu(a, b):
        return sum(1 for f in edges if set(f) == {a, b})

    a1 = mu(u, v)
    b1 = mu(v, w)
    c1 = mu(u, w)
    m = len(edges)
    n1 = m - a1 - b1 - c1
    vs = set(terms)
    for f in edges:
        vs |= set(f)
    P2 = 0
    for z in vs - set(terms):
        P2 += mu(u, z) * mu(z, w)
    return a1, b1, c1, n1, P2, m


def main():
    random.seed(20261124)
    bad = 0
    cnt = 0
    wit = []
    cases = []
    for _ in range(300):
        n = random.randint(3, 7)
        allp = list(combinations(range(n), 2))
        m = random.randint(0, min(len(allp), 13))
        E = sorted(random.sample(allp, m))
        tm = tuple(random.sample(range(n), 3))
        cases.append((E, tm))
    cases += [
        ([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], (0, 1, 2)),
        ([(0, 1), (1, 2), (0, 2), (0, 3), (3, 2)], (0, 1, 2)),
        ([(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)),
        ([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)], (1, 0, 4)),
        ([(0, 1), (1, 2), (2, 0), (0, 3), (3, 1), (1, 4), (4, 2), (2, 5)], (0, 1, 2)),
        # 多重边
        ([(0, 1), (0, 1), (0, 2), (0, 2), (1, 2)], (0, 1, 2)),
        ([(0, 1), (0, 2), (1, 2), (1, 2), (2, 3), (3, 0), (3, 0)], (0, 1, 2)),
    ]
    for E, tm in cases:
        E = [tuple(sorted(f)) for f in E]
        z = zvec(E, tm)
        a1, b1, c1, n1, P2, m = localX(E, tm)
        lhs = ((z[3][2] if len(z[3]) > 2 else 0) - (z[4][2] if len(z[4]) > 2 else 0)
               + (a1 + c1) * (b1 + c1))
        rhs = P2 + c1 * c1 + c1 * n1
        cnt += 1
        if lhs != rhs:
            bad += 1
            if len(wit) < 6:
                wit.append({"E": [list(f) for f in E], "terms": list(tm),
                            "lhs": lhs, "rhs": rhs, "local": [a1, b1, c1, n1, P2, m],
                            "z": z})
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                     "decycling_results", "finiten")
    with open(os.path.join(d, "r2443_shell2_identity.json"), "w", encoding="utf-8") as f:
        json.dump({"checked": cnt, "bad": bad, "witness": wit}, f, ensure_ascii=False, indent=1)
    print("checked", cnt, "bad", bad)


if __name__ == "__main__":
    main()

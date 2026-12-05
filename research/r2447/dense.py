# -*- coding: utf-8 -*-
"""R2447 (critical): tau_alpha >= 0 在稠密图上的强检验.
若普遍成立, 则 T_c = (1/2) sum_alpha tau_alpha t^{|alpha|} >=_coeff 0, 即 K.
"""
import sys
import os
import json
import random
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import zvec, Qof, forests, find, PHI  # noqa

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def cls_of(par, terms):
    u, v, w = terms
    cu, cv, cw = find(par, u), find(par, v), find(par, w)
    return IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]


def census(E, tm, rep, tag):
    E = [tuple(sorted(f)) for f in E]
    n = max([max(f) for f in E] + list(tm)) + 1
    m = len(E)
    fs = forests(E, n)
    tab = {}
    for (m1, pc1, p1) in fs:
        c1 = cls_of(p1, tm)
        for (m2, pc2, p2) in fs:
            c2 = cls_of(p2, tm)
            ph = PHI[c1][c2]
            if ph == 0:
                continue
            key = 0
            for i in range(m):
                key = key * 3 + (((m1 >> i) & 1) + ((m2 >> i) & 1))
            tab[key] = tab.get(key, 0) + ph
    rep["graphs"] += 1
    rep["pairs"] += len(fs) * len(fs)
    for key, tau in tab.items():
        rep["buckets"] += 1
        if tau < 0:
            rep["neg"] += 1
            rep["min"] = min(rep["min"], tau)
            if len(rep["wit"]) < 10:
                a = key
                alpha = [0] * m
                for i in range(m - 1, -1, -1):
                    alpha[i] = a % 3
                    a //= 3
                rep["wit"].append({"tag": tag, "E": [list(f) for f in E], "tm": list(tm),
                                   "alpha": alpha, "tau": tau})


def main():
    random.seed(20261206)
    rep = {"graphs": 0, "pairs": 0, "buckets": 0, "neg": 0, "min": 0, "wit": []}
    K = lambda n: list(combinations(range(n), 2))
    named = [("K4", 4, K(4)), ("K4+par", 4, K(4) + [(0, 1)]),
             ("K5", 5, K(5)), ("K5-e", 5, [f for f in K(5) if f != (3, 4)]),
             ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
             ("W5", 6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)] + [(5, i) for i in range(5)]),
             ("K4+2par", 4, K(4) + [(0, 1), (0, 2)]),
             ("theta222", 6, [(0, 1), (0, 3), (1, 2), (2, 3), (0, 5), (4, 5), (3, 4)]),
             ("C6+3", 6, [(i, (i + 1) % 6) for i in range(6)] + [(0, 2), (2, 4), (4, 0)])]
    for tag, n, E in named:
        for tm in list(combinations(range(n), 3))[:10]:
            census(E, tm, rep, tag)
    for _ in range(40):
        n = random.randint(6, 7)
        ap = list(combinations(range(n), 2))
        m = random.randint(9, 12)
        E = sorted(random.sample(ap, m))
        tm = tuple(random.sample(range(n), 3))
        census(E, tm, rep, "rand")
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_dense.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "pairs", "buckets", "neg", "min"]},
                     ensure_ascii=False, indent=1))
    print(json.dumps(rep["wit"][:5], ensure_ascii=False)[:900])


if __name__ == "__main__":
    main()

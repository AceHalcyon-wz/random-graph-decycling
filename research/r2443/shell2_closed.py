# -*- coding: utf-8 -*-
"""R2443: [t^2]B 的精确闭式与"避开 u,w 的边"切片上的三壳闭合.
闭式: [t^2]B = uP + c1u^2 + c1u n1u + vP + c1v^2 + c1v n1v + n1u c1v + n1v c1u - Da*Db,
Da = (a1+c1)(G-e) - (a1+c1)(G/e), Db = (b1+c1)(G-e) - (b1+c1)(G/e).
"""
import sys
import os
import random
import json
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import zvec, bilin, contract, deledge, coeff, PHI  # noqa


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
    return a1, b1, c1, n1, P2


def main():
    random.seed(20261125)
    rep = {"edges": 0, "closed_form_fail": 0, "t2_neg": 0,
           "avoid_uw_edges": 0, "avoid_uw_t2_neg": 0, "witness": []}
    cases = []
    for _ in range(120):
        n = random.randint(4, 7)
        allp = list(combinations(range(n), 2))
        m = random.randint(n, min(len(allp), 13))
        E = sorted(random.sample(allp, m))
        tm = tuple(random.sample(range(n), 3))
        cases.append((E, tm))
    cases += [([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], (0, 1, 2)),
              ([(i, 3 + j) for i in range(3) for j in range(3)], (0, 1, 2)),
              ([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)], (1, 0, 4))]
    for E, tm in cases:
        E = [tuple(sorted(f)) for f in E]
        for e in E:
            Gme = deledge(E, e)
            Ege, t2 = contract(E, tm, e)
            if len(set(t2)) < 3:
                continue
            u = zvec(Gme, tm)
            v = zvec(Ege, t2)
            B = bilin(u, v)
            au, bu, cu, nu = localX(Gme, tm)[:4]
            Pu = localX(Gme, tm)[4]
            av, bv, cv, nv = localX(Ege, t2)[:4]
            Pv = localX(Ege, t2)[4]
            Da = (au + cu) - (av + cv)
            Db = (bu + cu) - (bv + cv)
            pred = (Pu + cu * cu + cu * nu) + (Pv + cv * cv + cv * nv) + nu * cv + nv * cu - Da * Db
            rep["edges"] += 1
            if coeff(B, 2) != pred:
                rep["closed_form_fail"] += 1
                if len(rep["witness"]) < 6:
                    rep["witness"].append({"kind": "closed", "E": [list(f) for f in E],
                                           "terms": list(tm), "e": list(e),
                                           "B2": coeff(B, 2), "pred": pred,
                                           "local_u": [au, bu, cu, nu, Pu],
                                           "local_v": [av, bv, cv, nv, Pv]})
            if coeff(B, 2) < 0:
                rep["t2_neg"] += 1
            if e[0] not in tm and e[1] not in tm:
                rep["avoid_uw_edges"] += 1
                if coeff(B, 2) < 0:
                    rep["avoid_uw_t2_neg"] += 1
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2443_shell2_closed.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["edges", "closed_form_fail", "t2_neg",
                                          "avoid_uw_edges", "avoid_uw_t2_neg"]},
                     ensure_ascii=False, indent=1))
    print(json.dumps(rep["witness"][:3], ensure_ascii=False)[:1200])


if __name__ == "__main__":
    main()

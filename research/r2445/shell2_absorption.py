# -*- coding: utf-8 -*-
"""R2445: 壳 2 的吸收证书 —— 四类边分别核对:
A: e=xy 两端均非终端  => Delta_a=Delta_b=0;
B: e=ux            => DaDb=(mu_xv+mu_xw)*mu_xw <= c1v^2 + n1u*c1v;
C: e=vx            => DaDb=mu_xu*mu_xw <= uP;
D: e=wx            => DaDb=mu_xu*(mu_xv+mu_xu) <= c1v^2 + n1u*c1v.
全部整数精确; 同时核对 [t^2]B >= 0.
"""
import sys
import os
import random
import json
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import zvec, bilin, contract, deledge, coeff  # noqa


def localX(edges, terms):
    u, v, w = terms

    def mu(a, b):
        return sum(1 for f in edges if set(f) == {a, b})

    a1, b1, c1 = mu(u, v), mu(v, w), mu(u, w)
    n1 = len(edges) - a1 - b1 - c1
    vs = set(terms)
    for f in edges:
        vs |= set(f)
    P2 = sum(mu(u, z) * mu(z, w) for z in vs - set(terms))
    return a1, b1, c1, n1, P2


def main():
    random.seed(20261126)
    rep = {"cases": 0, "A": 0, "B": 0, "C": 0, "D": 0,
           "t2_neg": 0, "absorb_fail": 0, "witness": []}
    cases = []
    for _ in range(160):
        n = random.randint(4, 7)
        allp = list(combinations(range(n), 2))
        m = random.randint(n, min(len(allp), 13))
        E = sorted(random.sample(allp, m))
        tm = tuple(random.sample(range(n), 3))
        cases.append((E, tm))
    for E, tm in [([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], (0, 1, 2)),
                  ([(i, 3 + j) for i in range(3) for j in range(3)], (0, 1, 2)),
                  ([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)], (1, 0, 4)),
                  ([(0, 1), (0, 1), (0, 2), (0, 2), (1, 2), (2, 3)], (0, 1, 2)),
                  ([(0, 1), (0, 2), (1, 2), (1, 2), (2, 3), (3, 0), (3, 0)], (0, 1, 2))]:
        cases.append(([tuple(sorted(f)) for f in E], tm))

    for E, tm in cases:
        E = [tuple(sorted(f)) for f in E]
        u_, v_, w_ = tm
        for e in E:
            Gme = deledge(E, e)
            Ege, t2 = contract(E, tm, e)
            if len(set(t2)) < 3:
                continue
            u = zvec(Gme, tm)
            v = zvec(Ege, t2)
            B = bilin(u, v)
            au, bu, cu, nu, Pu = localX(Gme, tm)
            av, bv, cv, nv, Pv = localX(Ege, t2)
            Da = (au + cu) - (av + cv)
            Db = (bu + cu) - (bv + cv)
            corr = Da * Db
            six = ((Pu + cu * cu + cu * nu) + (Pv + cv * cv + cv * nv)
                   + nu * cv + nv * cu)
            rep["cases"] += 1
            if coeff(B, 2) < 0:
                rep["t2_neg"] += 1
            # 分类
            nterm = sum(1 for t in tm if t in e)
            if nterm == 0:
                rep["A"] += 1
                ok = (corr == 0) and (six == coeff(B, 2))
            elif u_ in e:
                rep["B"] += 1
                ok = (corr <= cv * cv + nu * cv) and (six - corr == coeff(B, 2))
            elif v_ in e:
                rep["C"] += 1
                ok = (corr <= Pu) and (six - corr == coeff(B, 2))
            else:
                rep["D"] += 1
                ok = (corr <= cv * cv + nu * cv) and (six - corr == coeff(B, 2))
            if not ok:
                rep["absorb_fail"] += 1
                if len(rep["witness"]) < 6:
                    rep["witness"].append({"E": [list(f) for f in E], "terms": list(tm),
                                           "e": list(e), "corr": corr, "cv": cv, "nu": nu,
                                           "Pu": Pu, "six": six, "B2": coeff(B, 2)})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2445_shell2_absorption.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["cases", "A", "B", "C", "D", "t2_neg",
                                          "absorb_fail"]}, ensure_ascii=False, indent=1))
    print(json.dumps(rep["witness"][:3], ensure_ascii=False)[:1000])


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R2444: t^2 壳在 T-N 边上的吸收判别: e=ux / e=vx / e=wx 的最小余量."""
import sys
import os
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
    terms = (0, 1, 2)
    rep = {"cases": 0, "t2_neg": 0, "per_type": {}}
    for n, emax in [(5, 10), (6, 12)]:
        allp = list(combinations(range(n), 2))
        # 只扫含 e 的图, e 取 (0,3)/(1,3)/(2,3) 三种 T-N
        for e in [(0, 3), (1, 3), (2, 3)]:
            rest = [f for f in allp if f != e]
            key = f"n{n}_e{e}"
            rep["per_type"].setdefault(key, {"count": 0, "min_t2": None, "min_slack6": None})
            for k in range(0, min(len(rest), emax - 1) + 1):
                for sub in combinations(rest, k):
                    E = sorted([e] + list(sub))
                    if len(E) > emax:
                        continue
                    Gme = deledge(E, e)
                    Ege, t2 = contract(E, terms, e)
                    if len(set(t2)) < 3:
                        continue
                    u = zvec(Gme, terms)
                    v = zvec(Ege, t2)
                    B = bilin(u, v)
                    au, bu, cu, nu, Pu = localX(Gme, terms)
                    av, bv, cv, nv, Pv = localX(Ege, t2)
                    Da = (au + cu) - (av + cv)
                    Db = (bu + cu) - (bv + cv)
                    six = (Pu + cu * cu + cu * nu) + (Pv + cv * cv + cv * nv) + nu * cv + nv * cu
                    t2c = coeff(B, 2)
                    rep["cases"] += 1
                    if t2c < 0:
                        rep["t2_neg"] += 1
                    d = rep["per_type"][key]
                    d["count"] += 1
                    d["min_t2"] = t2c if d["min_t2"] is None else min(d["min_t2"], t2c)
                    sl = six - Da * Db
                    d["min_slack6"] = sl if d["min_slack6"] is None else min(d["min_slack6"], sl)
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2444_tn_absorption.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()

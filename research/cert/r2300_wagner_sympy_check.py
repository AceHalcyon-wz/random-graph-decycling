# -*- coding: utf-8 -*-
"""R2300e: INDEPENDENT sympy verification of the Wagner sign certificates.

Third implementation path (integer-polynomial solver -> sympy symbolic
expansion -> coefficient comparison).  No floating point anywhere.
Reads signs from r2300_wagner_signs.json, rebuilds the S/A groups from the
graph, expands sum_S y_S (sum_A c(S,A) y_{A-S})^2 in sympy and compares
term-by-term with the multivariate Rayleigh difference Delta.
"""
import json
import os
from itertools import combinations

import sympy as sp

from r2290_square_cert import certificate, class_gfs, named
from r2300_wagner_basis import wagner_groups

HERE = os.path.dirname(os.path.abspath(__file__))


def run(name, signs):
    E = named().get(name)
    if E is None:
        E = ([(0, i) for i in range(1, 5)] +
             [(1, 2), (2, 3), (3, 4), (4, 1)])
    pairs = [(i, j) for i, j in combinations(range(len(E)), 2)
             if len(set(E[i]) | set(E[j])) == 4]
    e_idx, f_idx = pairs[0]
    e, f = E[e_idx], E[f_idx]
    nv = max(max(x) for x in E) + 1
    H = [E[k] for k in range(len(E)) if k not in (e_idx, f_idx)]
    m = len(H)
    gf = class_gfs(H, nv, (e[0], e[1], f[0], f[1]))
    Delta = certificate(gf, m)["N"]
    groups, _ = wagner_groups(H, nv, e, f)
    ys = sp.symbols(" ".join("y%d" % i for i in range(m)), positive=True)
    expr = 0
    si = 0
    for S, lst in groups.items():
        Q = 0
        for A, gamma in lst:
            mon = sp.Integer(1)
            for i in range(m):
                if gamma[i]:
                    mon *= ys[i]
            Q += signs[si] * mon
            si += 1
        pref = sp.Integer(1)
        for i in range(m):
            if S[i]:
                pref *= ys[i]
        expr += pref * sp.expand(Q ** 2)
    poly = sp.Poly(sp.expand(expr), *ys)
    got = {tuple(mon): int(c) for mon, c in zip(poly.monoms(), poly.coeffs())}
    want = {k: v for k, v in Delta.items() if v}
    return {"name": name, "nspins_used": si, "nspins_available": len(signs),
            "sympy_terms": len(got), "delta_terms": len(want),
            "identical": got == want,
            "max_abs_difference": max(
                [abs(got.get(k, 0) - want.get(k, 0)) for k in set(got) | set(want)] or [0])}


def main():
    d = json.load(open(os.path.join(HERE, "r2300_wagner_signs.json"),
                       encoding="utf-8"))
    out = []
    for name in d["summary"]["names"]:
        signs = d["detail"][name].get("signs")
        if signs is None:
            continue
        r = run(name, signs)
        out.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
    p = os.path.join(HERE, "r2300_wagner_sympy_check.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"all_identical": all(r["identical"] for r in out),
                   "detail": out}, fh, ensure_ascii=False, indent=1)
    print("ALL IDENTICAL", all(r["identical"] for r in out), flush=True)


if __name__ == "__main__":
    main()

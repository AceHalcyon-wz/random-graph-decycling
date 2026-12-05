# -*- coding: utf-8 -*-
"""R2447: 三条精确恒等式的核对.
(i)  cl(alpha) in {n,a,b} => tau_alpha = 0; cl(alpha)=c => tau = N^{nc}+N^{cn}+2N^{cc} >= 0.
(ii) T_c = c*(n+c) + (1/2) * sum_{cl(alpha)=e} tau_alpha.
(iii) sum_{cl(alpha)=e} tau_alpha = 2*(a*b+a*c+b*c-n*e).
"""
import sys
import os
import json
import random
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import zvec, Qof, forests, find, PHI, addp, mulp, trim  # noqa

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def cls_of(par, terms):
    u, v, w = terms
    cu, cv, cw = find(par, u), find(par, v), find(par, w)
    return IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]


def analyze(E, tm):
    E = [tuple(sorted(f)) for f in E]
    n = max([max(f) for f in E] + list(tm)) + 1
    m = len(E)
    fs = forests(E, n)
    buckets = {}
    acls = {}
    for (m1, pc1, p1) in fs:
        c1 = cls_of(p1, tm)
        for (m2, pc2, p2) in fs:
            c2 = cls_of(p2, tm)
            a = m1 | (m2 << m)
            if a not in acls:
                par = list(range(n))
                for i in range(m):
                    cnt = ((m1 >> i) & 1) + ((m2 >> i) & 1)
                    x, y = E[i]
                    for _ in range(cnt):
                        rx, ry = find(par, x), find(par, y)
                        if rx != ry:
                            par[rx] = ry
                acls[a] = cls_of(par, tm)
            ph = PHI[c1][c2]
            d = buckets.setdefault(a, {"tau": 0, "deg": 0, "N": {}})
            d["tau"] += ph
            if a == m1 | (m2 << m) and (m1 | m2) == m1 | m2:
                pass
            d["N"][(c1, c2)] = d["N"].get((c1, c2), 0) + 1
    # 度数
    for a in buckets:
        buckets[a]["deg"] = sum(((a >> i) & 1) + ((a >> (i + m)) & 1) for i in range(m))
    return buckets, acls, n


def main():
    random.seed(20261203)
    rep = {"graphs": 0, "fail_i": 0, "fail_ii": 0, "fail_iii": 0, "witness": []}
    cases = []
    n = 5
    allp = list(combinations(range(n), 2))
    for mask in range(1 << len(allp)):
        E = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        if len(E) <= 8:
            cases.append((E, (0, 1, 2)))
    for _ in range(80):
        n2 = random.randint(5, 6)
        ap = list(combinations(range(n2), 2))
        m = random.randint(3, min(len(ap), 9))
        cases.append((sorted(random.sample(ap, m)), tuple(random.sample(range(n2), 3))))

    for E, tm in cases:
        buckets, acls, nn = analyze(E, tm)
        z = zvec([tuple(sorted(f)) for f in E], tm)
        Q = Qof(z)
        rep["graphs"] += 1
        # (i)
        for a, d in buckets.items():
            ca = acls[a]
            if ca in (0, 1, 2):
                if d["tau"] != 0:
                    rep["fail_i"] += 1
                    if len(rep["witness"]) < 5:
                        rep["witness"].append({"kind": "(i)", "E": [list(f) for f in E],
                                               "tm": list(tm), "cls": ca, "tau": d["tau"]})
            elif ca == 3:
                N = d["N"]
                pred = N.get((0, 3), 0) + N.get((3, 0), 0) + 2 * N.get((3, 3), 0)
                if d["tau"] != pred or d["tau"] < 0:
                    rep["fail_i"] += 1
                    if len(rep["witness"]) < 5:
                        rep["witness"].append({"kind": "(i)-c", "tau": d["tau"], "pred": pred})
        # (ii) T_c = c(n+c) + 1/2 sum_{cl=e} tau
        degE = {}
        for a, d in buckets.items():
            if acls[a] == 4:
                degE[d["deg"]] = degE.get(d["deg"], 0) + d["tau"]
        half = [degE.get(k, 0) // 2 if degE.get(k, 0) % 2 == 0 else degE.get(k, 0) / 2
                for k in range(0, (max(degE) + 1) if degE else 1)]
        cn_c = addp(mulp(z[3], z[0]), mulp(z[3], z[3]))
        got = addp(cn_c, half)
        while got and got[-1] == 0:
            got.pop()
        got = [x if isinstance(x, int) else int(x) for x in got]
        if [float(x) for x in got] != [float(x) for x in list(Q)]:
            rep["fail_ii"] += 1
            if len(rep["witness"]) < 5:
                rep["witness"].append({"kind": "(ii)", "E": [list(f) for f in E],
                                       "tm": list(tm), "got": got, "Q": list(Q)})
        # (iii) sum_{cl=e} tau = 2(ab+ac+bc-ne)
        lhs = [degE.get(k, 0) for k in range(0, (max(degE) + 1) if degE else 1)]
        rhs = addp(addp(mulp(z[1], z[2]), mulp(z[1], z[3])),
                   addp(mulp(z[2], z[3]), [-2 * x for x in mulp(z[0], z[4])]))
        # 注意: rhs 已乘 2
        rhs = [2 * x for x in addp(addp(mulp(z[1], z[2]), mulp(z[1], z[3])), mulp(z[2], z[3]))]
        rhs = addp(rhs, [-2 * x for x in mulp(z[0], z[4])])
        while lhs and lhs[-1] == 0:
            lhs.pop()
        while rhs and rhs[-1] == 0:
            rhs.pop()
        if lhs != rhs:
            rep["fail_iii"] += 1
            if len(rep["witness"]) < 5:
                rep["witness"].append({"kind": "(iii)", "E": [list(f) for f in E],
                                       "tm": list(tm), "lhs": lhs, "rhs": rhs})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_identities.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "fail_i", "fail_ii", "fail_iii"]},
                     ensure_ascii=False))
    print(json.dumps(rep["witness"][:3], ensure_ascii=False)[:900])


if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-
"""R2447: 桶级结构定理的三条精确陈述核对.
(a) cl(alpha) in {n,a,b} => tau_alpha = 0;
(b) cl(alpha) = c      => tau_alpha = N^{nc}+N^{cn}+2N^{cc} >= 0;
(c) sum_alpha tau_alpha t^{|alpha|} = 2 T_c  (精确, 无 1/2 因子);
(d) 显式负桶见证: G = 星 {01,02,03}, 终端 (0,1,2), alpha = {2*01, 02} 给 tau = -2.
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


def buckets_of(E, tm):
    E = [tuple(sorted(f)) for f in E]
    n = max([max(f) for f in E] + list(tm)) + 1
    m = len(E)
    fs = forests(E, n)
    tab = {}
    acls = {}
    for (m1, pc1, p1) in fs:
        c1 = cls_of(p1, tm)
        for (m2, pc2, p2) in fs:
            c2 = cls_of(p2, tm)
            a = m1 | (m2 << m)
            if a not in acls:
                par = list(range(n))
                for i in range(m):
                    cnt = ((a >> i) & 1) + ((a >> (i + m)) & 1)
                    x, y = E[i]
                    for _ in range(cnt):
                        rx, ry = find(par, x), find(par, y)
                        if rx != ry:
                            par[rx] = ry
                acls[a] = cls_of(par, tm)
            ph = PHI[c1][c2]
            tab[a] = tab.get(a, 0) + ph
    return tab, acls


def main():
    random.seed(20261204)
    rep = {"graphs": 0, "fail_a": 0, "fail_b": 0, "fail_c": 0, "witness": []}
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
        tab, acls = buckets_of(E, tm)
        E = [tuple(sorted(f)) for f in E]
        m = len(E)
        z = zvec(E, tm)
        Q = Qof(z)
        rep["graphs"] += 1
        for a, tau in tab.items():
            ca = acls[a]
            if ca in (0, 1, 2) and tau != 0:
                rep["fail_a"] += 1
                if len(rep["witness"]) < 5:
                    rep["witness"].append({"kind": "a", "E": [list(f) for f in E],
                                           "tm": list(tm), "cls": ca, "tau": tau})
            if ca == 3 and tau < 0:
                rep["fail_b"] += 1
                if len(rep["witness"]) < 5:
                    rep["witness"].append({"kind": "b", "E": [list(f) for f in E],
                                           "tm": list(tm), "tau": tau})
        # (c) sum_alpha tau t^|alpha| = 2 Q
        deg = {}
        for a, tau in tab.items():
            d = sum(((a >> i) & 1) + ((a >> (i + m)) & 1) for i in range(m))
            deg[d] = deg.get(d, 0) + tau
        got = [deg.get(k, 0) for k in range(0, (max(deg) + 1) if deg else 1)]
        want = [2 * x for x in Q]
        while got and got[-1] == 0:
            got.pop()
        while want and want[-1] == 0:
            want.pop()
        if got != want:
            rep["fail_c"] += 1
            if len(rep["witness"]) < 5:
                rep["witness"].append({"kind": "c", "E": [list(f) for f in E],
                                       "tm": list(tm), "got": got, "2Q": want})

    # (d) 显式见证: 星 01,02,03, 终端 (0,1,2), alpha = {2*01, 02}
    Estar = [(0, 1), (0, 2), (0, 3)]
    tab, acls = buckets_of(Estar, (0, 1, 2))
    # alpha: 边 0 计 2, 边 1 计 1 -> 位模式 1|2=3 在 m1 与 m2 编码中
    # 直接枚举 m1,m2 找 alpha 匹配
    n = 4
    m = 3
    fs = forests([tuple(sorted(f)) for f in Estar], n)
    target = None
    for (m1, pc1, p1) in fs:
        for (m2, pc2, p2) in fs:
            cnt = [((m1 >> i) & 1) + ((m2 >> i) & 1) for i in range(m)]
            if cnt == [2, 1, 0]:
                key = m1 | (m2 << m)
                target = (key, pc1, pc2, cls_of(p1, (0, 1, 2)), cls_of(p2, (0, 1, 2)))
                break
        if target:
            break
    rep["witness_d"] = {
        "E": [list(f) for f in Estar], "alpha_multiplicities": [2, 1, 0],
        "tau": tab.get(target[0]) if target else None,
        "bucket_cls": acls.get(target[0]) if target else None,
    }
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_struct_theorem.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "fail_a", "fail_b", "fail_c"]},
                     ensure_ascii=False))
    print(json.dumps(rep["witness_d"], ensure_ascii=False))
    print(json.dumps(rep["witness"][:3], ensure_ascii=False)[:700])


if __name__ == "__main__":
    main()

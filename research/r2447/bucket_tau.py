# -*- coding: utf-8 -*-
"""R2447 A 弧: 桶级分解 tau_alpha = sum_{(F,G): F⊎G=alpha} Phi_{cl F, cl G} 的取号普查.
T_c = sum_alpha tau_alpha t^{|alpha|} 是恒等式(每个森林对唯一决定 alpha);
若 tau_alpha >= 0 全成立则 T_c >=_coeff 0 立得. D-361 提示逐 alpha 判决无效, 本条给出量化见证.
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


def tau_table(edges, terms):
    """返回 {alpha: tau_alpha} 与 T_c 的检查."""
    m = len(edges)
    n = max([max(f) for f in edges] + list(terms)) + 1
    fs = forests(edges, n)  # (mask, pc, par)
    tab = {}
    for (m1, pc1, p1) in fs:
        c1 = cls_of(p1, terms)
        for (m2, pc2, p2) in fs:
            c2 = cls_of(p2, terms)
            ph = PHI[c1][c2]
            if ph == 0:
                continue
            a = m1 | (m2 << m)  # 联合的多重集编码 (每边 2 bit)
            key = (a, pc1 + pc2)
            tab[key] = tab.get(key, 0) + ph
    return tab, fs


def main():
    random.seed(20261128)
    rep = {"graphs": 0, "neg_buckets": 0, "min_tau": 0, "witness": [], "bad_sum": 0}
    # n=5 全部标号图 (m<=8) 乘全部三元组
    n = 5
    allp = list(combinations(range(n), 2))
    for mask in range(1 << len(allp)):
        E = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        if len(E) > 8:
            continue
        for tm in combinations(range(n), 3):
            tab, fs = tau_table(E, tm)
            rep["graphs"] += 1
            # 恒等式核对: sum_alpha tau_alpha t^{|alpha|} == T_c
            Q = Qof(zvec(E, tm))
            deg = {}
            for (key, val) in tab.items():
                d = key[1]
                deg[d] = deg.get(d, 0) + val
            got = [deg.get(d, 0) for d in range(0, (max(deg) + 1) if deg else 1)]
            want = list(Q)
            while got and got[-1] == 0:
                got.pop()
            while want and want[-1] == 0:
                want.pop()
            if got != want:
                rep["bad_sum"] += 1
                if len(rep["witness"]) < 5:
                    rep["witness"].append({"kind": "sum", "E": [list(f) for f in E],
                                           "tm": list(tm), "got": got, "want": want})
            for (key, val) in tab.items():
                if val < 0:
                    rep["neg_buckets"] += 1
                    rep["min_tau"] = min(rep["min_tau"], val)
                    if len(rep["witness"]) < 8:
                        rep["witness"].append({"kind": "neg", "E": [list(f) for f in E],
                                               "tm": list(tm), "tau": val,
                                               "deg": key[1], "alpha_bits": key[0]})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2447_bucket_tau.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "neg_buckets", "min_tau", "bad_sum"]},
                     ensure_ascii=False, indent=1))
    print(json.dumps(rep["witness"][:4], ensure_ascii=False)[:1200])


if __name__ == "__main__":
    main()

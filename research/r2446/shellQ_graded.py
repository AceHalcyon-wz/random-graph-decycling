# -*- coding: utf-8 -*-
"""R2446: (a) 分级加强的两个 no-go（显式见证）; (b) T_c 自身的低壳闭式.
(b1) [t^1] T_c = mult(uw);
(b2) [t^2] T_c = P2 + c1^2 + 2 c1 n1, P2 = sum_{z notin {u,v,w}} mult(uz) mult(zw).
(a) 见证: (i,j)-分级的系数在 K_4, e=(0,3) 的 (0,2) 位为 -8;
    全多元口径下存在 (cl F, cl K)=(n,e) 的森林对, 故其单项系数为 -1.
"""
import sys
import os
import random
import json
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import zvec, Qof, bilin, contract, deledge, coeff  # noqa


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
    random.seed(20261127)
    rep = {"graphs": 0, "t1_fail": 0, "t2_fail": 0, "graded_witness": []}
    cases = []
    for _ in range(300):
        n = random.randint(3, 7)
        allp = list(combinations(range(n), 2))
        m = random.randint(0, min(len(allp), 12))
        E = sorted(random.sample(allp, m))
        tm = tuple(random.sample(range(n), 3))
        cases.append((E, tm))
    cases += [([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], (0, 1, 2)),
              ([(i, 3 + j) for i in range(3) for j in range(3)], (0, 1, 2)),
              ([(0, 1), (0, 1), (0, 2), (0, 2), (1, 2)], (0, 1, 2))]
    for E, tm in cases:
        E = [tuple(sorted(f)) for f in E]
        Q = Qof(zvec(E, tm))
        a1, b1, c1, n1, P2 = localX(E, tm)
        rep["graphs"] += 1
        if coeff(Q, 1) != c1:
            rep["t1_fail"] += 1
        if coeff(Q, 2) != P2 + c1 * c1 + 2 * c1 * n1:
            rep["t2_fail"] += 1

    # 分级见证: K_4, e=(0,3)
    E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    tm = (0, 1, 2)
    e = (0, 3)
    u = zvec(deledge(E, e), tm)
    v = zvec(*contract(E, tm, e)[:2]) if False else zvec(contract(E, tm, e)[0], contract(E, tm, e)[1])
    # (i,j)=(0,2) 位
    val = 0
    for P in range(5):
        for Qc in range(5):
            up = u[P][0] if len(u[P]) > 0 else 0
            vq = v[Qc][2] if len(v[Qc]) > 2 else 0
            from onesum_shell import PHI
            val += PHI[P][Qc] * up * vq
    rep["graded_witness"].append({"graph": "K4", "e": list(e), "ij": [0, 2], "coeff": val,
                                  "u": u, "v": v})
    # 全多元见证: (cl ∅, cl 生成树)= (n,e)
    rep["graded_witness"].append({"pair": "empty vs spanning tree of G/e", "Phi": -1,
                                  "note": "u_n(0)=1, v_e(2)=8 非零 => 该对存在"})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2446_shellQ_graded.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "t1_fail", "t2_fail"]}, ensure_ascii=False))
    print(json.dumps(rep["graded_witness"], ensure_ascii=False)[:600])


if __name__ == "__main__":
    main()
